#!/bin/sh
# firewall-warning.sh -- Print a visible banner if the network firewall
# failed to initialize during container start. Sourced from ~/.zshrc so
# every new shell sees the warning (otherwise a silent fail-open is too
# easy to miss, and the whole point of the claude-code sandbox is to run
# with --dangerously-skip-permissions behind a working firewall).

_fw_status_file="/run/firewall/status"
if [ ! -f "$_fw_status_file" ]; then
    # start-firewall.sh writes this file first thing; without it the firewall
    # never ran in this container and egress is NOT restricted.
    printf '\n\033[1;31m═══════════════════════════════════════════════════════════════\033[0m\n'
    printf '\033[1;31m⚠  WARNING: Network firewall has not run in this container.\033[0m\n'
    printf '\033[1;31m   Egress is NOT restricted.\033[0m\n'
    printf '\033[1;31m   Start: sudo /usr/local/bin/start-firewall.sh\033[0m\n'
    printf '\033[1;31m═══════════════════════════════════════════════════════════════\033[0m\n\n'
elif [ "$(cat "$_fw_status_file" 2>/dev/null)" = "failed" ]; then
    printf '\n\033[1;31m═══════════════════════════════════════════════════════════════\033[0m\n'
    printf '\033[1;31m⚠  WARNING: Network firewall failed to initialize.\033[0m\n'
    printf '\033[1;31m   Egress is BLOCKED (firewall failed closed) — network may not work.\033[0m\n'
    printf '\033[1;31m   Retry: sudo /usr/local/bin/start-firewall.sh\033[0m\n'
    printf '\033[1;31m   Logs:  /run/firewall/init.log\033[0m\n'
    printf '\033[1;31m═══════════════════════════════════════════════════════════════\033[0m\n\n'
fi
# Egress proxy (egress-proxy-start): only the hosts in egress-allow.txt depend on
# it, so a failure there is a yellow notice, shown when the firewall itself is up.
_proxy_status_file="/run/firewall/proxy-status"
if [ "$(cat "$_fw_status_file" 2>/dev/null)" = "ok" ] && [ -f "$_proxy_status_file" ] \
    && [ "$(cat "$_proxy_status_file" 2>/dev/null)" = "failed" ]; then
    printf '\n\033[1;33m⚠  Egress proxy is not working: Codex and Antigravity cannot reach\033[0m\n'
    printf '\033[1;33m   OpenAI / Google. Everything else is unaffected.\033[0m\n'
    printf '\033[1;33m   Logs:  /run/firewall/init.log, /var/log/egress-proxy/error.log\033[0m\n'
    printf '\033[1;33m   Retry (as root, from the Docker host):\033[0m\n'
    printf '\033[1;33m     docker exec -u 0 <container> /usr/local/sbin/egress-proxy-start\033[0m\n\n'
fi
unset _fw_status_file _proxy_status_file
