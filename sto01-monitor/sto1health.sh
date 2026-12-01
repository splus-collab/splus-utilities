#!/bin/sh
# sto1health.sh - read-only storage health report for sto01 (FreeNAS 11.1 / FreeBSD 11.1).
# Meant to run as an SSH forced command (command="/mnt/data/admin/sto1health.sh" in
# root's authorized key). Mode comes from $SSH_ORIGINAL_COMMAND, or $1 when run
# by hand: "quick" (default) or "full". The value is only compared against fixed
# strings, never evaluated. Any other value means quick.

PATH=/sbin:/bin:/usr/sbin:/usr/bin:/usr/local/sbin:/usr/local/bin
export PATH

TIMEOUT=/usr/bin/timeout
LIMIT=60
TW=/usr/local/sbin/tw_cli
SMARTCTL=/usr/local/sbin/smartctl

req=${SSH_ORIGINAL_COMMAND:-$1}
case "$req" in
    full) mode=full ;;
    *) mode=quick ;;
esac

section() {
    printf '==== %s ====\n' "$1"
}

# Run a command with a time limit; stderr goes to stdout; failure never aborts.
run() {
    "$TIMEOUT" "$LIMIT" "$@" 2>&1
}

section boottime
run sysctl -n kern.boottime

section date
run date +%s

section tw_units
run "$TW" /c0 show

section tw_alarms
run "$TW" /c0 show alarms | tail -n 200

section tw_bbu
run "$TW" /c0/bbu show status

# -p is not used: unsure it is valid together with -o on FreeBSD 11.1 zpool;
# the poller strips the % sign from the cap column instead.
section zpool_list
run zpool list -H -o name,size,alloc,free,cap,health

section zpool_status
run zpool status

section zpool_status_x
run zpool status -x

if [ "$mode" = full ]; then
    ports=$(run "$TW" /c0 show | awk '$1 ~ /^p[0-9]+$/ && $2 != "NOT-PRESENT" { print $1 }')
    for p in $ports; do
        section "smart $p"
        run "$SMARTCTL" -H -A -d "3ware,${p#p}" /dev/tws0
    done
fi

section end
