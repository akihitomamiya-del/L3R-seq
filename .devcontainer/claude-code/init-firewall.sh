#!/bin/bash
set -euo pipefail  # Exit on error, undefined vars, and pipeline failures
IFS=$'\n\t'       # Stricter word splitting

# Defense-in-depth: pin PATH so tool resolution never depends on the caller's
# environment (the sudoers secure_path Default is then no longer load-bearing).
# Mirrors the sudoers secure_path exactly so no tool resolution changes.
export PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/snap/bin

# Fail CLOSED. The reset-to-ACCEPT + flush below opens egress before the
# allowlist is rebuilt, so ANY early exit in between (a failed fetch/resolve, or
# a raced second invocation hitting the non-idempotent `ipset create`) would
# otherwise leave egress wide open. This EXIT trap slams default policies to
# DROP unless the script ran all the way through verification. Under
# --dangerously-skip-permissions, losing egress is the safe failure direction.
_FW_COMPLETED=0
_fail_closed() {
    if [ "$_FW_COMPLETED" -ne 1 ]; then
        echo "ERROR: init-firewall.sh did not complete — failing CLOSED (default-DROP egress)." >&2
        iptables -P INPUT DROP   2>/dev/null || true
        iptables -P FORWARD DROP 2>/dev/null || true
        iptables -P OUTPUT DROP  2>/dev/null || true
    fi
}
trap _fail_closed EXIT

# 1. Extract Docker DNS info BEFORE any flushing
DOCKER_DNS_RULES=$(iptables-save -t nat | grep "127\.0\.0\.11" || true)

# Reset default policies to ACCEPT so a retry after a failed run
# (which may have left DROP policies) can still reach the network.
iptables -P INPUT ACCEPT
iptables -P FORWARD ACCEPT
iptables -P OUTPUT ACCEPT

# Flush existing rules and delete existing ipsets
iptables -F
iptables -X
iptables -t nat -F
iptables -t nat -X
iptables -t mangle -F
iptables -t mangle -X
ipset destroy allowed-domains 2>/dev/null || true

# 2. Selectively restore ONLY internal Docker DNS resolution
if [ -n "$DOCKER_DNS_RULES" ]; then
    echo "Restoring Docker DNS rules..."
    iptables -t nat -N DOCKER_OUTPUT 2>/dev/null || true
    iptables -t nat -N DOCKER_POSTROUTING 2>/dev/null || true
    echo "$DOCKER_DNS_RULES" | xargs -L 1 iptables -t nat
else
    echo "No Docker DNS rules to restore"
fi

# First allow DNS and localhost before any restrictions
# Allow outbound DNS
iptables -A OUTPUT -p udp --dport 53 -j ACCEPT
# Allow inbound DNS responses
iptables -A INPUT -p udp --sport 53 -j ACCEPT
# Allow outbound SSH
iptables -A OUTPUT -p tcp --dport 22 -j ACCEPT
# Allow inbound SSH responses
iptables -A INPUT -p tcp --sport 22 -m state --state ESTABLISHED -j ACCEPT
# Allow localhost
iptables -A INPUT -i lo -j ACCEPT
iptables -A OUTPUT -o lo -j ACCEPT

# Create ipset with CIDR support
ipset create allowed-domains hash:net

# Fetch GitHub meta information and aggregate + add their IP ranges
echo "Fetching GitHub IP ranges..."
gh_ranges=$(curl -s https://api.github.com/meta)
if [ -z "$gh_ranges" ]; then
    echo "ERROR: Failed to fetch GitHub IP ranges"
    exit 1
fi

if ! echo "$gh_ranges" | jq -e '.web and .api and .git' >/dev/null; then
    echo "ERROR: GitHub API response missing required fields"
    exit 1
fi

echo "Processing GitHub IPs..."
while read -r cidr; do
    if [[ ! "$cidr" =~ ^[0-9]{1,3}\.[0-9]{1,3}\.[0-9]{1,3}\.[0-9]{1,3}/[0-9]{1,2}$ ]]; then
        echo "ERROR: Invalid CIDR range from GitHub meta: $cidr"
        exit 1
    fi
    echo "Adding GitHub range $cidr"
    ipset add allowed-domains "$cidr" -exist
done < <(echo "$gh_ranges" | jq -r '(.web + .api + .git)[]' | aggregate -q)

# Resolve and add other allowed domains
for domain in \
    "registry.npmjs.org" \
    "api.anthropic.com" \
    "marketplace.visualstudio.com" \
    "vscode.blob.core.windows.net" \
    "update.code.visualstudio.com"; do
    echo "Resolving $domain..."
    ips=$(dig +noall +answer A "$domain" | awk '$4 == "A" {print $5}')
    if [ -z "$ips" ]; then
        echo "ERROR: Failed to resolve $domain"
        exit 1
    fi

    while read -r ip; do
        if [[ ! "$ip" =~ ^[0-9]{1,3}\.[0-9]{1,3}\.[0-9]{1,3}\.[0-9]{1,3}$ ]]; then
            echo "ERROR: Invalid IP from DNS for $domain: $ip"
            exit 1
        fi
        echo "Adding $ip for $domain"
        ipset add allowed-domains "$ip" -exist
    done < <(echo "$ips")
done

# Optional domains — resolution failures are non-fatal (WARNING + skip),
# unlike the required loop above which aborts the whole firewall.
#
# Telemetry / feature-flags.  Claude Code tolerates these being blocked,
# so a retired hostname must NOT take the egress firewall down with it.
# statsig.anthropic.com is NXDOMAIN as of 2026-05 — it previously sat in
# the required loop above and silently disabled all network restrictions
# (fail-open).  See upstream anthropics/claude-code#55623.
#
# VS Code Remote / Codespaces infrastructure.
# These CDN and relay domains let the browser-based editor download the
# VS Code server, install extensions, and establish the websocket tunnel.
# Some may not resolve outside Codespaces or may use CNAME-only records.
#
# NOTE: gallerycdn.vsassets.io uses a wildcard CNAME — the bare domain has
# no A record, but {publisher}.gallerycdn.vsassets.io resolves via Akamai.
# We resolve a synthetic subdomain ("x.gallerycdn.vsassets.io") to discover
# the CDN IPs.  Similarly for gallery.vsassets.io.
for domain in \
    "sentry.io" \
    "statsig.anthropic.com" \
    "statsig.com" \
    "github.dev" \
    "vscode-cdn.net" \
    "x.gallerycdn.vsassets.io" \
    "x.gallery.vsassets.io" \
    "global.rel.tunnels.api.visualstudio.com" \
    "online.visualstudio.com" \
    "dc.services.visualstudio.com" \
    "default.exp-tas.com" \
    "vscode.download.prss.microsoft.com"; do
    echo "Resolving $domain (optional)..."
    ips=$(dig +noall +answer A "$domain" 2>/dev/null | awk '$4 == "A" {print $5}')
    if [ -z "$ips" ]; then
        echo "WARNING: Could not resolve $domain — skipping"
        continue
    fi
    while read -r ip; do
        if [[ "$ip" =~ ^[0-9]{1,3}\.[0-9]{1,3}\.[0-9]{1,3}\.[0-9]{1,3}$ ]]; then
            echo "Adding $ip for $domain"
            ipset add allowed-domains "$ip" -exist
        fi
    done < <(echo "$ips")
done

# Get host IP from default route
HOST_IP=$(ip route | grep default | cut -d" " -f3)
if [ -z "$HOST_IP" ]; then
    echo "ERROR: Failed to detect host IP"
    exit 1
fi

HOST_NETWORK=$(echo "$HOST_IP" | sed "s/\.[0-9]*$/.0\/24/")
echo "Host network detected as: $HOST_NETWORK"

# Set up remaining iptables rules
iptables -A INPUT -s "$HOST_NETWORK" -j ACCEPT
iptables -A OUTPUT -d "$HOST_NETWORK" -j ACCEPT

# ---------------------------------------------------------------------------
# Egress proxy: an allowlist of HOSTNAMES for services whose addresses change
# ---------------------------------------------------------------------------
# OpenAI (Codex) sits behind Cloudflare and Google's API hosts (Antigravity)
# rotate over many front-end addresses, so resolving them once, as above,
# would go stale. Instead, any HTTPS connection to an address NOT in
# allowed-domains is redirected to a local nginx (egress-proxy.conf) that reads
# the requested hostname from the TLS handshake (SNI; nothing is decrypted)
# and forwards only hostnames listed in /etc/egress-proxy/egress-allow.txt.
# Only nginx's worker user (egress-proxy) may open port-443 connections to
# addresses outside allowed-domains.
# Everything in this section is NON-FATAL: if the proxy cannot start, the rules
# above stay exactly as they were (only the listed hosts are unreachable), and
# /run/firewall/proxy-status makes the shell banner say so.
EGRESS_DIR=/etc/egress-proxy
EGRESS_RUN=/run/egress-proxy
EGRESS_PORT=15443
PROXY_STATUS_FILE=/run/firewall/proxy-status
mkdir -p /run/firewall
echo "failed" > "$PROXY_STATUS_FILE"
chmod 644 "$PROXY_STATUS_FILE"

start_egress_proxy() {
    # Called as an `if` condition, where set -e is off: every step checks itself.
    local conf="$EGRESS_DIR/egress-proxy.conf" allow="$EGRESS_DIR/egress-allow.txt"
    id egress-proxy >/dev/null 2>&1 || { echo "WARNING: user egress-proxy missing (image older than the proxy?)"; return 1; }
    command -v nginx >/dev/null 2>&1 || { echo "WARNING: nginx is not installed"; return 1; }
    { [ -r "$conf" ] && [ -r "$allow" ]; } || { echo "WARNING: $EGRESS_DIR is incomplete"; return 1; }
    mkdir -p "$EGRESS_RUN" /var/log/egress-proxy || return 1
    chmod 0755 "$EGRESS_RUN" /var/log/egress-proxy || return 1

    # nginx resolves the requested names itself, through the container's DNS.
    local ns
    ns=$(awk '$1 == "nameserver" && $2 ~ /^[0-9.]+$/ { print $2; exit }' /etc/resolv.conf)
    [ -n "$ns" ] || { echo "WARNING: no IPv4 nameserver in /etc/resolv.conf"; return 1; }
    printf 'resolver %s ipv6=off valid=30s;\nresolver_timeout 5s;\n' "$ns" > "$EGRESS_RUN/resolver.conf" || return 1

    # egress-allow.txt -> nginx map: allowed name -> "<name>:443"; anything
    # else (or no name) -> 127.0.0.1:1, a closed port, so the connection fails.
    local line host n=0
    local re='^\.?[a-z0-9]([a-z0-9-]*[a-z0-9])?(\.[a-z0-9]([a-z0-9-]*[a-z0-9])?)+$'
    local -A seen=()
    {
        echo 'map $ssl_preread_server_name $egress_upstream {'
        echo '    hostnames;'
        echo '    default 127.0.0.1:1;'
        while read -r line || [ -n "$line" ]; do
            host=${line%%#*}
            host=$(printf '%s' "$host" | tr -d ' \t\r' | tr 'A-Z' 'a-z')
            [ -z "$host" ] && continue
            if [[ ! "$host" =~ $re ]]; then
                echo "WARNING: skipping invalid entry in egress-allow.txt: $host" >&2
                continue
            fi
            [ -n "${seen[$host]:-}" ] && continue
            seen[$host]=1
            echo "    $host \$ssl_preread_server_name:443;"
            n=$((n + 1))
        done < "$allow"
        echo '}'
    } > "$EGRESS_RUN/allow-map.conf" || return 1
    echo "Egress proxy: $n hostnames allowed"

    # (Re)start nginx; stop the instance of an earlier run of this script first.
    if [ -s "$EGRESS_RUN/nginx.pid" ] && kill -0 "$(cat "$EGRESS_RUN/nginx.pid")" 2>/dev/null; then
        nginx -c "$conf" -s stop 2>/dev/null || true
        for _ in 1 2 3 4 5 6 7 8 9 10; do
            [ -s "$EGRESS_RUN/nginx.pid" ] || break
            sleep 0.5
        done
    fi
    nginx -t -q -c "$conf" || { echo "WARNING: nginx rejected $conf"; return 1; }
    nginx -c "$conf" || { echo "WARNING: nginx did not start"; return 1; }
    return 0
}

EGRESS_PROXY_UP=0
if start_egress_proxy; then
    # nat: port-443 traffic to addresses outside allowed-domains (and not from
    # nginx itself, not local, not the host network) goes to the proxy.
    # filter: nginx's workers may then connect out on 443.
    if iptables -t nat -N EGRESS_PROXY \
        && iptables -t nat -A EGRESS_PROXY -d 127.0.0.0/8 -j RETURN \
        && iptables -t nat -A EGRESS_PROXY -d "$HOST_NETWORK" -j RETURN \
        && iptables -t nat -A EGRESS_PROXY -m set --match-set allowed-domains dst -j RETURN \
        && iptables -t nat -A EGRESS_PROXY -m owner --uid-owner egress-proxy -j RETURN \
        && iptables -t nat -A EGRESS_PROXY -p tcp -j REDIRECT --to-ports "$EGRESS_PORT" \
        && iptables -t nat -A OUTPUT -p tcp --dport 443 -j EGRESS_PROXY \
        && iptables -A OUTPUT -p tcp --dport 443 -m owner --uid-owner egress-proxy -j ACCEPT; then
        EGRESS_PROXY_UP=1
        echo "Egress proxy active on 127.0.0.1:$EGRESS_PORT"
    else
        echo "WARNING: could not install the egress proxy rules (kernel without the owner or REDIRECT match?); removing them"
        iptables -t nat -D OUTPUT -p tcp --dport 443 -j EGRESS_PROXY 2>/dev/null || true
        iptables -t nat -F EGRESS_PROXY 2>/dev/null || true
        iptables -t nat -X EGRESS_PROXY 2>/dev/null || true
        iptables -D OUTPUT -p tcp --dport 443 -m owner --uid-owner egress-proxy -j ACCEPT 2>/dev/null || true
    fi
else
    echo "WARNING: egress proxy not started: the hosts in egress-allow.txt (Codex, Antigravity) are unreachable"
fi

# Set default policies to DROP first
iptables -P INPUT DROP
iptables -P FORWARD DROP
iptables -P OUTPUT DROP

# First allow established connections for already approved traffic
iptables -A INPUT -m state --state ESTABLISHED,RELATED -j ACCEPT
iptables -A OUTPUT -m state --state ESTABLISHED,RELATED -j ACCEPT

# Then allow only specific outbound traffic to allowed domains
iptables -A OUTPUT -m set --match-set allowed-domains dst -j ACCEPT

# Explicitly REJECT all other outbound traffic for immediate feedback
iptables -A OUTPUT -j REJECT --reject-with icmp-admin-prohibited

echo "Firewall configuration complete"
echo "Verifying firewall rules..."
if curl --connect-timeout 5 https://example.com >/dev/null 2>&1; then
    echo "ERROR: Firewall verification failed - was able to reach https://example.com"
    exit 1
else
    echo "Firewall verification passed - unable to reach https://example.com as expected"
fi

# Verify GitHub API access
if ! curl --connect-timeout 5 https://api.github.com/zen >/dev/null 2>&1; then
    echo "ERROR: Firewall verification failed - unable to reach https://api.github.com"
    exit 1
else
    echo "Firewall verification passed - able to reach https://api.github.com as expected"
fi

# Egress proxy check (non-fatal, see the egress proxy section). example.com
# above was refused by the proxy; a listed Google host must get through it.
if [ "$EGRESS_PROXY_UP" -eq 1 ]; then
    if curl -sS -o /dev/null --connect-timeout 5 --max-time 15 https://oauth2.googleapis.com/ 2>/dev/null; then
        echo "Egress proxy verification passed - reached https://oauth2.googleapis.com through it"
        echo "ok" > "$PROXY_STATUS_FILE"
    else
        echo "WARNING: egress proxy is running but https://oauth2.googleapis.com is unreachable (see /var/log/egress-proxy/error.log)"
    fi
fi

# All rules applied and both reachability checks passed — mark success so the
# EXIT trap (installed near the top) leaves the real ruleset in place instead
# of failing closed.
_FW_COMPLETED=1
