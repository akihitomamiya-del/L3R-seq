#!/bin/sh
# firewall-warning.sh -- Print a visible banner if the network firewall
# is not up in this container. Sourced from ~/.zshrc so every new shell sees
# the warning (otherwise a silent fail-open is too easy to miss, and the whole
# point of the claude-code sandbox is to run with
# --dangerously-skip-permissions behind a working firewall). Prints nothing
# when all is well, so `sh /usr/local/bin/firewall-warning.sh` is also the
# check to run by hand.
#
# A status counts only if start-firewall.sh wrote it in THIS start of the
# container: /run survives a container restart, the firewall rules do not.
# start-firewall.sh records the start (container-start-id) in
# /run/firewall/start-id; without a match the firewall has not run since the
# container started.

_fw_status_file="/run/firewall/status"
_fw_status=$(cat "$_fw_status_file" 2>/dev/null)
_fw_now=$(/usr/local/bin/container-start-id 2>/dev/null)
_fw_current=0
if [ -f "$_fw_status_file" ] && [ -n "$_fw_now" ] \
    && [ "$(cat /run/firewall/start-id 2>/dev/null)" = "$_fw_now" ]; then
    _fw_current=1
fi

if [ "$_fw_current" != 1 ]; then
    printf '\n\033[1;31m═══════════════════════════════════════════════════════════════\033[0m\n'
    printf '\033[1;31m⚠  WARNING: Network firewall has not run since this container started.\033[0m\n'
    printf '\033[1;31m   Egress is NOT restricted.\033[0m\n'
    printf '\033[1;31m   Start: sudo /usr/local/bin/start-firewall.sh\033[0m\n'
    printf '\033[1;31m═══════════════════════════════════════════════════════════════\033[0m\n\n'
elif [ "$_fw_status" != "ok" ]; then
    printf '\n\033[1;31m═══════════════════════════════════════════════════════════════\033[0m\n'
    printf '\033[1;31m⚠  WARNING: Network firewall failed to initialize.\033[0m\n'
    printf '\033[1;31m   Egress is BLOCKED (firewall failed closed) — network may not work.\033[0m\n'
    printf '\033[1;31m   Retry: sudo /usr/local/bin/start-firewall.sh\033[0m\n'
    printf '\033[1;31m   Logs:  /run/firewall/init.log\033[0m\n'
    printf '\033[1;31m═══════════════════════════════════════════════════════════════\033[0m\n\n'
# Egress proxy (egress-proxy-start): only the hosts in egress-allow.txt depend on
# it, so a failure there is a yellow notice, shown when the firewall itself is up.
# (init-firewall.sh starts the proxy, so its status is from this start too.)
elif [ "$(cat /run/firewall/proxy-status 2>/dev/null)" = "failed" ]; then
    printf '\n\033[1;33m⚠  Egress proxy is not working: Codex and Antigravity cannot reach\033[0m\n'
    printf '\033[1;33m   OpenAI / Google. Everything else is unaffected.\033[0m\n'
    printf '\033[1;33m   Logs:  /run/firewall/init.log, /var/log/egress-proxy/error.log\033[0m\n'
    printf '\033[1;33m   Retry (as root, from the Docker host):\033[0m\n'
    printf '\033[1;33m     docker exec -u 0 <container> /usr/local/sbin/egress-proxy-start\033[0m\n\n'
fi
unset _fw_status_file _fw_status _fw_now _fw_current
