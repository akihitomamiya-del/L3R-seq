#!/bin/sh
# egress-denied -- hostnames the dev container's egress proxy refused, with
# counts (most frequent first). "-" = a connection that named no host.
# To allow one: add it to .devcontainer/claude-code/egress-allow.txt, rebuild.
#   egress-denied          all refusals since container start
#   egress-denied -f       follow new refusals as they happen
log=/var/log/egress-proxy/access.log
if [ ! -r "$log" ]; then
    echo "egress-denied: $log not found (is the egress proxy running? cat /run/firewall/proxy-status)" >&2
    exit 1
fi
if [ "${1:-}" = "-f" ]; then
    tail -n 0 -F "$log" | awk '$3 == "127.0.0.1:1" { print $1, $2; fflush() }'
else
    awk '$3 == "127.0.0.1:1" { print $2 }' "$log" | sort | uniq -c | sort -rn
fi
