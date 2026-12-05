#!/bin/bash
# start-firewall.sh -- Initialize the network firewall with retries.
# Called by devcontainer postStartCommand. Wraps init-firewall.sh to
# handle transient failures (DNS not ready, network not yet available)
# that can occur during early container startup.
#
# Writes the final status ("ok" or "failed") to /run/firewall/status, and
# which start of the container it belongs to to /run/firewall/start-id, so
# that firewall-warning.sh (sourced from ~/.zshrc) can display a visible
# banner in every new shell if the firewall did not come up in this start.

set -euo pipefail
# Pin PATH (defense-in-depth; don't depend on caller env / sudoers secure_path).
# Mirrors the sudoers secure_path exactly so no tool resolution changes.
export PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/snap/bin

# Keep runtime state under /run (root-owned 0755 — NOT world-writable like
# /tmp). This stops the unprivileged vscode user from pre-planting a symlink at
# these paths to trick this root-run script into writing or chmod-ing an
# arbitrary file (a /tmp TOCTOU primitive).
STATE_DIR="/run/firewall"
LOG="$STATE_DIR/init.log"
STATUS_FILE="$STATE_DIR/status"
START_ID_FILE="$STATE_DIR/start-id"
MAX_RETRIES=3
RETRY_DELAY=5

# /run survives a container restart but the firewall rules do not, so
# firewall-warning.sh trusts a status only if it was written in the current
# start of the container (see container-start-id). Never fatal: the firewall
# must start even if this fails, and the banner then warns instead.
record_start_id() {
    { /usr/local/bin/container-start-id > "$START_ID_FILE" \
        || echo unknown > "$START_ID_FILE"; chmod 644 "$START_ID_FILE"; } 2>/dev/null || true
}

# Run only while the firewall is NOT yet complete in this container. vscode may
# run this script with sudo, and init-firewall.sh opens egress for a few
# seconds while it rebuilds the rules, so re-running it on demand would be a
# way around the firewall. init-firewall.sh creates the empty chain FW_READY as
# its last step; only root can create or remove it, and a container restart
# starts with empty rules (no marker), so the firewall is then set up again.
# The status file is NOT used for this: /run survives a container restart.
# (A deliberate re-initialisation, as root from the Docker host:
#  docker exec -u 0 <container> /usr/local/bin/init-firewall.sh)
if iptables -n -L FW_READY >/dev/null 2>&1; then
    # The marker shows that the firewall is complete in this start of the
    # container, so record that. Needed when root ran init-firewall.sh
    # directly (e.g. after a restart that skipped postStartCommand): the
    # status would otherwise still be the one from an earlier start, and the
    # banner would keep warning.
    { mkdir -p "$STATE_DIR" && chmod 0755 "$STATE_DIR" && record_start_id \
        && echo "ok" > "$STATUS_FILE" && chmod 644 "$STATUS_FILE"; } 2>/dev/null || true
    echo "Firewall already active in this container; not re-running it."
    exit 0
fi

mkdir -p "$STATE_DIR"
chmod 0755 "$STATE_DIR"

echo "=== Firewall init starting at $(date -Iseconds) ===" | tee "$LOG"

# Mark status as "failed" up-front so partial runs don't look healthy.
# (First the status, then the start: a status from an earlier start must never
# be paired with this start's ID while the rules are not in place yet.)
echo "failed" > "$STATUS_FILE"
chmod 644 "$STATUS_FILE"
record_start_id

for attempt in $(seq 1 "$MAX_RETRIES"); do
    echo "[Attempt $attempt/$MAX_RETRIES]" | tee -a "$LOG"
    if /usr/local/bin/init-firewall.sh >> "$LOG" 2>&1; then
        echo "Firewall active (attempt $attempt)" | tee -a "$LOG"
        echo "ok" > "$STATUS_FILE"
        exit 0
    fi
    echo "Attempt $attempt failed" | tee -a "$LOG"
    [ "$attempt" -lt "$MAX_RETRIES" ] && sleep "$RETRY_DELAY"
done

echo "ERROR: Firewall failed after $MAX_RETRIES attempts. See $LOG" >&2
# init-firewall.sh fails CLOSED (its EXIT trap sets default-DROP), so after a
# failed run egress is BLOCKED rather than open.
echo "WARNING: Firewall did not initialize — egress is BLOCKED (fail-closed)." | tee -a "$LOG"
# Exit 0 so postStartCommand does not abort the container rebuild; the "failed"
# status file + firewall-warning.sh banner in every new shell surface the state.
exit 0
