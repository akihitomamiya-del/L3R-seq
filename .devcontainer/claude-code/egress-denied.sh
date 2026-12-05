#!/bin/sh
# egress-denied -- hostnames the dev container's egress proxy refused, with
# counts (most frequent first). "(no name)" = a connection that named no host
# (nginx logs an empty name as "-").
#   egress-denied          all refusals since the proxy started
#   egress-denied -f       follow new refusals as they happen
# To allow a hostname: add it to .devcontainer/claude-code/egress-allow.txt and
# rebuild, or (no rebuild, from the Docker host) see
# /usr/local/sbin/egress-proxy-start.
log=/var/log/egress-proxy/access.log
deny='unix:/run/egress-proxy/deny.sock'
if [ ! -r "$log" ]; then
    echo "egress-denied: $log not found (is the egress proxy running? cat /run/firewall/proxy-status)" >&2
    exit 1
fi
# Log fields: time upstream status sent received seconds name (name last).
names() { awk -v d="$deny" '$2 == d { $1 = $2 = $3 = $4 = $5 = $6 = ""; sub(/^ +/, ""); print (($0 == "" || $0 == "-") ? "(no name)" : $0); fflush() }'; }
if [ "${1:-}" = "-f" ]; then
    tail -n 0 -F "$log" | names
else
    names < "$log" | sort | uniq -c | sort -rn
fi
