#!/bin/sh
# container-start-id -- print an identifier of the current start of this
# container: the host's boot ID and the start time of PID 1 (field 22 of
# /proc/1/stat, in clock ticks since the host booted). Every start of the
# container has a new PID 1, so the value changes with each start and stays
# the same while the container runs.
#
# Why: /run is not cleared when the container restarts (it is not a tmpfs
# here), so /run/firewall/status can still say "ok" from an earlier start
# while the firewall rules, which live in the container's network namespace,
# are gone. That happens when something starts the container without running
# postStartCommand (`docker start`, or a tool that skips the lifecycle
# commands). start-firewall.sh records this value in /run/firewall/start-id
# next to the status; firewall-warning.sh compares it with the current value.
set -eu
boot=$(cat /proc/sys/kernel/random/boot_id)
# Field 2 is the command name in parentheses and may contain spaces, so count
# from the last ") ": field 3 is then the 1st field and field 22 the 20th.
start=$(sed 's/.*) //' /proc/1/stat | cut -d' ' -f20)
case "$start" in '' | *[!0-9]*) exit 1 ;; esac
[ -n "$boot" ] || exit 1
echo "$boot $start"
