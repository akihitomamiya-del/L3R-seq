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

# IPv6: the rules below filter IPv4 only, so IPv6 is closed except loopback.
# Docker networks have no IPv6 unless the daemon enables it; this keeps a
# change there from silently opening an unfiltered path. Fatal only if IPv6
# could not be closed AND has a default route (i.e. would actually be open).
close_ipv6() {
    ip6tables -P INPUT DROP && ip6tables -P FORWARD DROP && ip6tables -P OUTPUT DROP \
        && ip6tables -F && ip6tables -X \
        && ip6tables -A INPUT -i lo -j ACCEPT && ip6tables -A OUTPUT -o lo -j ACCEPT \
        && ip6tables -A OUTPUT -j REJECT --reject-with icmp6-adm-prohibited
}
if close_ipv6; then
    echo "IPv6 closed (loopback only)"
elif ip -6 route show default 2>/dev/null | grep -q .; then
    echo "ERROR: IPv6 has a default route but could not be closed"
    exit 1
else
    echo "WARNING: ip6tables not usable; IPv6 has no default route, so nothing is exposed"
fi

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
# DNS only to the resolvers in /etc/resolv.conf (before: UDP 53 to ANY server,
# which let any process send data straight to a DNS server of its choosing).
# A loopback resolver (Docker's embedded DNS, 127.0.0.11) is covered by the lo
# rules below. Data hidden in queries that the resolver forwards (DNS
# tunnelling) is not stopped by this.
NAMESERVERS=$(awk '$1 == "nameserver" && $2 ~ /^[0-9]+\.[0-9]+\.[0-9]+\.[0-9]+$/ { print $2 }' /etc/resolv.conf)
if [ -z "$NAMESERVERS" ]; then
    echo "ERROR: no IPv4 nameserver in /etc/resolv.conf"
    exit 1
fi
while read -r ns; do
    case "$ns" in 127.*) continue ;; esac
    echo "Allowing DNS to $ns"
    iptables -A OUTPUT -p udp -d "$ns" --dport 53 -j ACCEPT
    iptables -A INPUT -p udp -s "$ns" --sport 53 -j ACCEPT
done <<< "$NAMESERVERS"
# Outbound SSH: no general rule any more (it allowed port 22 to ANY server).
# SSH to GitHub still works through the address allowlist below (GitHub's
# published ranges); everything else is refused just before the host-network
# rule, see there.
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

# SSH only to the address allowlist (in practice GitHub), never to the Docker
# host or anything else. VS Code forwards the user's SSH agent into the
# container, so with port 22 open any process here could log in to the host
# with the user's key, and on the host control Docker, i.e. leave the sandbox.
iptables -A OUTPUT -p tcp --dport 22 -m set ! --match-set allowed-domains dst -j REJECT --reject-with icmp-admin-prohibited

# Set up remaining iptables rules
iptables -A INPUT -s "$HOST_NETWORK" -j ACCEPT
iptables -A OUTPUT -d "$HOST_NETWORK" -j ACCEPT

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

# Egress proxy (egress-proxy-start): HTTPS by HOSTNAME for services whose
# addresses change constantly (OpenAI behind Cloudflare, Google's front ends),
# which the address list above cannot hold. Started only now, with the DROP
# policy in place, so it adds nothing to the open window at the top of this
# script. Non-fatal: if it fails, the rules above stay exactly as they are
# (only the hosts in egress-allow.txt are unreachable) and
# /run/firewall/proxy-status makes the shell banner say so.
if /usr/local/sbin/egress-proxy-start; then
    echo "Egress proxy active"
else
    echo "WARNING: egress proxy not working: the hosts in egress-allow.txt (Codex, Antigravity) are unreachable"
fi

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

# Marker for start-firewall.sh: the firewall is complete in this network
# namespace, so a further `sudo start-firewall.sh` refuses to run (re-running
# this script opens egress while it rebuilds the rules). Only root can create
# or remove it; a container restart starts with empty rules and no marker.
iptables -N FW_READY

# All rules applied and both reachability checks passed — mark success so the
# EXIT trap (installed near the top) leaves the real ruleset in place instead
# of failing closed.
_FW_COMPLETED=1
