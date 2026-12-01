#!/bin/bash
# Tests for sto01_monitor.sh. No ssh or network: notifications go through the
# STO01_MONITOR_NOTIFY_CMD testing hook (or a fake curl / ssh on PATH) and the
# input comes from the fixtures in tests/fixtures/.
# Usage: bash sto01-monitor/tests/test_monitor.sh   (exit status 0 = all passed)

set -u
HERE=$(cd "$(dirname "$0")" && pwd)
MON="$HERE/../sto01_monitor.sh"
FX="$HERE/fixtures"

BASE=${TMPDIR:-/ssdsto1/data/mnt}
if [ ! -d "$BASE" ] || [ ! -w "$BASE" ]; then BASE=/tmp; fi
ROOT=$(mktemp -d "$BASE/sto01-test.XXXXXX") || { echo "cannot create temp dir" >&2; exit 1; }
trap 'rm -rf "${ROOT:?}"' EXIT
export TMPDIR="$ROOT"
OLDPATH=$PATH

RED=$'\xf0\x9f\x94\xb4'
OKM=$'\xe2\x9c\x85'
TAB=$'\t'
TODAY=$(date '+%Y-%m-%d')

FAILS=0
CASE=""
CASE_OK=1
NCASE=0

# ------------------------------------------------------------ test helpers

begin() {
    CASE=$1
    CASE_OK=1
    NCASE=$((NCASE + 1))
    T="$ROOT/case.$NCASE"
    STATE="$T/state"
    OUT="$T/out"
    mkdir -p "$T/bin" "$OUT"
    PATH=$OLDPATH
    HOOK="$T/hook.sh"
    cat > "$HOOK" <<'EOF'
#!/bin/bash
[ -n "${STO01_TEST_FAIL:-}" ] && exit 1
n=$(ls "$STO01_TEST_OUT" | wc -l)
cp "$1" "$STO01_TEST_OUT/msg.$(printf '%03d' $((n + 1)))"
EOF
    chmod +x "$HOOK"
    export STO01_MONITOR_NOTIFY_CMD="$HOOK"
    export STO01_TEST_OUT="$OUT"
    unset STO01_TEST_FAIL
    CONF24="$T/c24.conf"
    CONF0="$T/c0.conf"
    write_conf "$CONF24" 24
    write_conf "$CONF0" 0
    CONF=$CONF24
}

end() {
    PATH=$OLDPATH
    if [ "$CASE_OK" -eq 1 ]; then
        echo "PASS $CASE"
    else
        echo "FAIL $CASE"
        FAILS=$((FAILS + 1))
    fi
}

# write_conf FILE SUMMARY_HOUR [extra config lines...]
write_conf() {
    local f=$1 hour=$2 line
    shift 2
    {
        printf 'STATE_DIR=%s\n' "$STATE"
        printf 'SUMMARY_HOUR=%s\n' "$hour"
        printf 'POOL_CAP_WARN=85\nUNREACHABLE_AFTER=2\n'
        for line in "$@"; do printf '%s\n' "$line"; done
    } > "$f"
    chmod 600 "$f"
}

# check DESCRIPTION COMMAND [ARGS...]
check() {
    local desc=$1
    shift
    if ! "$@"; then
        CASE_OK=0
        printf '    check failed: %s\n' "$desc"
    fi
}

eq() { [ "$1" = "$2" ]; }
has() { grep -qF -- "$2" "$1"; }
lacks() { ! grep -qF -- "$2" "$1"; }
has_line() { grep -qFx -- "$2" "$1"; }
empty_file() { [ -f "$1" ] && [ ! -s "$1" ]; }
no_file() { [ ! -e "$1" ]; }

# mon ARGS...: runs the monitor with $CONF; sets RC, $T/stdout, $T/stderr
mon() {
    "$MON" --config "$CONF" "$@" > "$T/stdout" 2> "$T/stderr"
    RC=$?
}

clear_out() { rm -f "${OUT:?}"/*; }

# step MODE FILE: one real run on a fixture, with a clean message box
step() {
    clear_out
    mon --mode "$1" --input "$2"
}

nmsg() { ls "$OUT" | wc -l | tr -d ' '; }
msgfile() { printf '%s/msg.%03d' "$OUT" "$1"; }
allmsgs() { cat "$OUT"/msg.* 2>/dev/null > "$T/all"; printf '%s' "$T/all"; }
scalar() { sed -n "s/^$1=//p" "$STATE/scalars.env"; }
nlines() { awk 'END { print NR }' "$1"; }
smart_ports() { cut -f1 "$STATE/smart.tsv" | sort -u | tr '\n' ' '; }

# fixture variants (written into $T, path printed)
fx_bbu_failed() { sed 's/^\(bbu  *On  *Yes  *\)OK/\1Failed/' "$FX/healthy.txt" > "$T/bbu.txt"; printf '%s' "$T/bbu.txt"; }
fx_bumped() {
    awk '/^197 Current_Pending_Sector/ && !d { sub(/ 0$/, " 2"); d = 1 } { print }' "$FX/healthy.txt" > "$T/bumped.txt"
    printf '%s' "$T/bumped.txt"
}
fx_smart_failed() {
    awk '/test result: PASSED/ && !d { sub(/PASSED/, "FAILED!"); d = 1 } { print }' "$FX/healthy.txt" > "$T/sfail.txt"
    printf '%s' "$T/sfail.txt"
}
fx_boot() { sed "s/sec = 1795000000/sec = $1/" "$FX/healthy.txt" > "$T/boot.txt"; printf '%s' "$T/boot.txt"; }
fx_broken_units() {
    awk '/^==== tw_units ====/ { print; print "garbage"; skip = 1; next } /^==== tw_alarms ====/ { skip = 0 } !skip { print }' \
        "$FX/degraded.txt" > "$T/broken.txt"
    printf '%s' "$T/broken.txt"
}
fx_extra_alarms() {
    awk '/^==== tw_bbu ====/ {
        print "c0   [Fri Nov 27 2026 03:00:00]  ERROR     Drive timeout: unit=1, port=28"
        print "c0   [Fri Nov 27 2026 03:05:00]  INFO      Rebuild progress 40%: unit=1"
    } { print }' "$FX/degraded.txt" > "$T/extra.txt"
    printf '%s' "$T/extra.txt"
}
fx_many_alarms() {
    awk '/^==== tw_bbu ====/ {
        for (i = 1; i <= 100; i++)
            printf "c0   [Fri Nov 27 2026 03:%02d:%02d]  ERROR     Drive timeout number %03d on unit=1 port=28 slot=7 enclosure=0 retry=exhausted\n", i % 60, i % 60, i
    } { print }' "$FX/healthy.txt" > "$T/many.txt"
    printf '%s' "$T/many.txt"
}
fx_pool72() { sed 's/87%/72%/' "$FX/pool_errors.txt" > "$T/pool72.txt"; printf '%s' "$T/pool72.txt"; }

# ------------------------------------------------------------------- cases

t_healthy_first_run() {
    begin "healthy first run is silent and seeds the state"
    step full "$FX/healthy.txt"
    check "rc 0" eq "$RC" 0
    check "no message" eq "$(nmsg)" 0
    check "no problems" empty_file "$STATE/problems.tsv"
    check "2 alarms seeded" eq "$(nlines "$STATE/alarms_seen.txt")" 2
    check "boottime" eq "$(scalar boottime)" 1795000000
    check "SMART baseline ports" eq "$(smart_ports)" "p28 p30 p39 "
    end
}

t_problem_diff() {
    begin "healthy -> degraded -> unchanged -> healthy"
    step full "$FX/healthy.txt"
    step quick "$FX/degraded.txt"
    check "one message" eq "$(nmsg)" 1
    local m
    m=$(msgfile 1)
    check "prefix" has "$m" "[sto01] "
    check "unit red" has "$m" "$RED unit:u1"
    check "port red" has "$m" "$RED port:p33"
    check "REBUILDING" has "$m" "REBUILDING"
    check "DEVICE-ERROR" has "$m" "DEVICE-ERROR"
    check "no bbu problem" lacks "$STATE/problems.tsv" "bbu"
    step quick "$FX/degraded.txt"
    check "unchanged: silence" eq "$(nmsg)" 0
    step full "$FX/healthy.txt"
    check "recovery: one message" eq "$(nmsg)" 1
    m=$(msgfile 1)
    check "unit resolved" has "$m" "$OKM unit:u1 resolved"
    check "port resolved" has "$m" "$OKM port:p33 resolved"
    check "problems cleared" empty_file "$STATE/problems.tsv"
    end
}

t_changed_text() {
    begin "changed problem text is updated but not re-alerted"
    step full "$FX/healthy.txt"
    step quick "$FX/degraded.txt"
    awk -F'\t' -v OFS='\t' '$1 == "unit:u1" { $2 = "stale text" } { print }' "$STATE/problems.tsv" > "$T/p.tmp"
    mv "$T/p.tmp" "$STATE/problems.tsv"
    step quick "$FX/degraded.txt"
    check "silence" eq "$(nmsg)" 0
    check "text refreshed" has "$STATE/problems.tsv" "REBUILDING"
    end
}

t_pool_problems() {
    begin "pool errors, vdev errors and capacity"
    step quick "$FX/pool_errors.txt"
    check "one message" eq "$(nmsg)" 1
    check "errors line" has_line "$STATE/problems.tsv" "pool:data:errors${TAB}Permanent errors have been detected in the following files:"
    check "vdev C3" has "$STATE/problems.tsv" "C3"
    check "cap 87" has_line "$STATE/problems.tsv" "pool:data2:cap${TAB}pool data2 at 87% capacity (warn at 85%)"
    check "no data2 errors" lacks "$STATE/problems.tsv" "pool:data2:errors"
    check "no boot vdev" lacks "$STATE/problems.tsv" "pool:freenas-boot:vdev"
    end
}

t_bbu_failure() {
    begin "BBU failure"
    step full "$(fx_bbu_failed)"
    check "bbu problem" has_line "$STATE/problems.tsv" "bbu${TAB}BBU status Failed"
    end
}

t_smart_increase() {
    begin "SMART raw increase against the baseline"
    local b
    step full "$FX/healthy.txt"
    check "first observation is a baseline" eq "$(nmsg)" 0
    b=$(fx_bumped)
    step full "$b"
    check "one message" eq "$(nmsg)" 1
    check "attribute named" has "$(msgfile 1)" "Current_Pending_Sector"
    check "raw 0 -> 2" has "$(msgfile 1)" "raw 0 -> 2"
    check "no problems" empty_file "$STATE/problems.tsv"
    step full "$b"
    check "same value again: silence" eq "$(nmsg)" 0
    end
}

t_smart_health_carried() {
    begin "SMART health problem is carried over on quick runs"
    step full "$FX/healthy.txt"
    step full "$(fx_smart_failed)"
    check "problem recorded" has "$STATE/problems.tsv" "smart:p28:health"
    check "alerted" has "$(msgfile 1)" "$RED smart:p28:health"
    step quick "$(fx_pool72)"
    check "problem kept" has "$STATE/problems.tsv" "smart:p28:health"
    check "not mentioned again" lacks "$(allmsgs)" "smart:p28:health"
    end
}

t_alarm_seeding() {
    begin "first run seeds alarms, a new ERROR alerts, a new INFO is collected"
    step quick "$FX/degraded.txt"
    check "rc 0" eq "$RC" 0
    check "no alarm event" lacks "$(allmsgs)" "tw_cli alarm"
    check "5 alarms seeded" eq "$(nlines "$STATE/alarms_seen.txt")" 5
    check "no INFO collected" empty_file "$STATE/info_alarms.txt"
    step quick "$(fx_extra_alarms)"
    check "one message" eq "$(nmsg)" 1
    check "ERROR alerted" has "$(msgfile 1)" "Drive timeout"
    check "INFO not alerted" lacks "$(msgfile 1)" "Rebuild progress"
    check "INFO collected" eq "$(nlines "$STATE/info_alarms.txt")" 1
    end
}

t_info_in_summary() {
    begin "INFO alarms go to the daily summary"
    step full "$FX/healthy.txt"
    CONF=$CONF0
    step quick "$FX/degraded.txt"
    check "two messages" eq "$(nmsg)" 2
    check "alarm in the first" has "$(msgfile 1)" "Drive error detected"
    check "INFO not in the first" lacks "$(msgfile 1)" "Rebuild started"
    check "summary second" has "$(msgfile 2)" "[sto01] Daily summary"
    check "INFO in the summary" has "$(msgfile 2)" "Rebuild started"
    check "INFO list cleared" empty_file "$STATE/info_alarms.txt"
    end
}

t_reboot_event() {
    begin "reboot event only when boot time moves by more than 60 s"
    step full "$FX/healthy.txt"
    step full "$(fx_boot 1795000030)"
    check "jitter: silence" eq "$(nmsg)" 0
    step full "$(fx_boot 1795600000)"
    check "one message" eq "$(nmsg)" 1
    check "rebooted" has "$(msgfile 1)" "rebooted"
    end
}

t_parse_failure() {
    begin "parse failure keeps the previous problems"
    step full "$FX/healthy.txt"
    step quick "$FX/degraded.txt"
    step quick "$(fx_broken_units)"
    check "parse problem" has "$STATE/problems.tsv" "parse:tw_units"
    check "unit kept" has "$STATE/problems.tsv" "unit:u1"
    check "port kept" has "$STATE/problems.tsv" "port:p33"
    check "one message" eq "$(nmsg)" 1
    check "parse alerted" has "$(msgfile 1)" "parse:tw_units"
    check "no resolution" lacks "$(msgfile 1)" "resolved"
    end
}

t_unreachable() {
    begin "truncated output counts as failure; unreachable after N; reachable again"
    step quick "$FX/truncated.txt"
    check "rc 0" eq "$RC" 0
    check "fail_count 1" eq "$(scalar fail_count)" 1
    check "checks_failed 1" eq "$(scalar checks_failed)" 1
    check "no message" eq "$(nmsg)" 0
    check "no problems" empty_file "$STATE/problems.tsv"
    step quick "$FX/truncated.txt"
    check "one message" eq "$(nmsg)" 1
    check "unreachable" has "$(msgfile 1)" "$RED sto01 unreachable (2 consecutive failed runs): output truncated"
    step quick "$FX/truncated.txt"
    check "alerted once only" eq "$(nmsg)" 0
    check "fail_count 3" eq "$(scalar fail_count)" 3
    step full "$FX/healthy.txt"
    check "reachable again" has "$(msgfile 1)" "$OKM sto01 reachable again after 3 failed runs"
    check "one message" eq "$(nmsg)" 1
    check "fail_count 0" eq "$(scalar fail_count)" 0
    step full "$FX/healthy.txt"
    check "quiet again" eq "$(nmsg)" 0
    end
}

t_recovery_before_threshold() {
    begin "recovery before the threshold sends nothing"
    step quick "$FX/truncated.txt"
    step full "$FX/healthy.txt"
    check "no message" eq "$(nmsg)" 0
    check "fail_count 0" eq "$(scalar fail_count)" 0
    end
}

t_summary_trigger() {
    begin "daily summary trigger"
    step quick "$FX/pool_errors.txt"
    check "problems only, no summary" eq "$(nmsg)" 1
    check "no summary date yet" eq "$(scalar last_summary_date)" ""
    CONF=$CONF0
    step quick "$FX/pool_errors.txt"
    check "summary sent" eq "$(nmsg)" 1
    local m
    m=$(msgfile 1)
    check "header" has "$m" "[sto01] Daily summary $TODAY"
    check "units" has "$m" "u0 RAID-5 OK"
    check "pool line" has "$m" "data ONLINE 61% used | scan: scrub in progress"
    check "open problem" has "$m" "pool:data:errors"
    check "checks counted" has "$m" "Checks since last summary: 2 ok, 0 failed"
    check "date stored" eq "$(scalar last_summary_date)" "$TODAY"
    step quick "$FX/pool_errors.txt"
    check "same day: silence" eq "$(nmsg)" 0
    sed -i 's/^last_summary_date=.*/last_summary_date=2000-01-01/' "$STATE/scalars.env"
    step quick "$FX/pool_errors.txt"
    check "new day: summary" eq "$(nmsg)" 1
    check "counters were reset" has "$(msgfile 1)" "Checks since last summary: 2 ok, 0 failed"
    end
}

t_dry_run() {
    begin "dry-run prints, writes no state, sends nothing"
    mon --dry-run --input "$FX/degraded.txt"
    check "rc 0" eq "$RC" 0
    check "message printed" has "$T/stdout" "[sto01] $RED "
    check "unit printed" has "$T/stdout" "$RED unit:u1"
    check "no state dir" no_file "$STATE"
    check "nothing sent" eq "$(nmsg)" 0
    end
}

t_real_run() {
    begin "real run sends once and persists state"
    step quick "$FX/degraded.txt"
    check "rc 0" eq "$RC" 0
    check "one message" eq "$(nmsg)" 1
    check "prefix" has "$(msgfile 1)" "[sto01] "
    check "state saved" has "$STATE/problems.tsv" "unit:u1"
    check "problems sorted" eq "$(cut -f1 "$STATE/problems.tsv" | tr '\n' ' ')" "port:p33 unit:u1 "
    step quick "$FX/degraded.txt"
    check "second run silent" eq "$(nmsg)" 0
    check "no temp files left" eq "$(ls -A "$STATE" | grep -c '^\.new')" 0
    end
}

t_all_notifiers_fail() {
    begin "all notifiers failing leaves the state unwritten and retries"
    export STO01_TEST_FAIL=1
    step quick "$FX/degraded.txt"
    check "rc 1" eq "$RC" 1
    check "state not written" no_file "$STATE/problems.tsv"
    check "stderr says so" has "$T/stderr" "state not saved"
    unset STO01_TEST_FAIL
    step quick "$FX/degraded.txt"
    check "rc 0" eq "$RC" 0
    check "alert retried" eq "$(nmsg)" 1
    check "state written" has "$STATE/problems.tsv" "unit:u1"
    end
}

t_test_flag() {
    begin "--test sends to the notifier"
    mon --test
    check "rc 0" eq "$RC" 0
    check "one message" eq "$(nmsg)" 1
    check "text" has "$(msgfile 1)" "[sto01] test message"
    unset STO01_MONITOR_NOTIFY_CMD
    mon --test
    check "no notifier: rc 2" eq "$RC" 2
    end
}

t_no_notifier() {
    begin "no notifier configured: messages are printed, state is saved"
    unset STO01_MONITOR_NOTIFY_CMD
    step quick "$FX/degraded.txt"
    check "rc 0" eq "$RC" 0
    check "printed" has "$T/stdout" "$RED unit:u1"
    check "state saved" has "$STATE/problems.tsv" "unit:u1"
    end
}

t_split_message() {
    begin "messages longer than 4000 bytes are split on line boundaries"
    local c joined expected many sz big=0
    step full "$FX/healthy.txt"
    many=$(fx_many_alarms)
    mon --dry-run --input "$many"
    expected=$(awk '/^-{40}$/ { exit } { print }' "$T/stdout")
    step full "$many"
    check "several chunks" [ "$(nmsg)" -ge 3 ]
    joined=""
    for c in "$OUT"/msg.*; do
        sz=$(wc -c < "$c")
        [ "$sz" -le 4000 ] || big=1
        joined="${joined:+$joined$'\n'}$(cat "$c")"
    done
    check "every chunk <= 4000 bytes" eq "$big" 0
    check "chunks rejoin to the message" eq "$joined" "$expected"
    check "all 100 alarms delivered" eq "$(grep -o 'tw_cli alarm' "$(allmsgs)" | awk 'END { print NR }')" 100
    end
}

make_fake_curl() {
    cat > "$T/bin/curl" <<'EOF'
#!/bin/bash
{ printf '%s\n' "$@"; printf -- '--end--\n'; } >> "$FAKE_CURL_LOG"
prev=""
for a in "$@"; do
    case $prev in
        --config) cp "$a" "$FAKE_CURL_CFG" ;;
        --upload-file) cp "$a" "$FAKE_CURL_UPLOAD" ;;
    esac
    case $a in text@*) cp "${a#text@}" "$FAKE_CURL_TEXT" ;; esac
    prev=$a
done
reply=${FAKE_CURL_REPLY-}
[ -n "$reply" ] || reply='{"ok":true,"result":{}}'
printf '%s' "$reply"
EOF
    chmod +x "$T/bin/curl"
    export FAKE_CURL_LOG="$T/curl.log" FAKE_CURL_CFG="$T/curl.cfg" FAKE_CURL_UPLOAD="$T/curl.upload" FAKE_CURL_TEXT="$T/curl.text"
    unset FAKE_CURL_REPLY
    PATH="$T/bin:$OLDPATH"
}

t_telegram() {
    begin "telegram: token stays off the command line, API errors are failures"
    make_fake_curl
    unset STO01_MONITOR_NOTIFY_CMD
    write_conf "$CONF24" 24 'TELEGRAM_BOT_TOKEN=123456:SECRETTOKEN' 'TELEGRAM_CHAT_ID=4242'
    step quick "$FX/degraded.txt"
    check "rc 0" eq "$RC" 0
    check "token not in argv" lacks "$T/curl.log" "SECRETTOKEN"
    check "token in the config file" has "$T/curl.cfg" "https://api.telegram.org/bot123456:SECRETTOKEN/sendMessage"
    check "chat id passed" has "$T/curl.log" "chat_id=4242"
    check "text from a file" has "$T/curl.log" "text@"
    check "text content" has "$T/curl.text" "[sto01] $RED "
    check "state saved" has "$STATE/problems.tsv" "unit:u1"
    rm -rf "${STATE:?}"
    export FAKE_CURL_REPLY='{"ok":false,"error_code":400,"description":"chat not found"}'
    step quick "$FX/degraded.txt"
    check "API error: rc 1" eq "$RC" 1
    check "description logged" has "$T/stderr" "chat not found"
    check "token not logged" lacks "$T/stderr" "SECRETTOKEN"
    check "state not written" no_file "$STATE/problems.tsv"
    end
}

t_email() {
    begin "email: one rcpt per recipient, headers and encoded body"
    make_fake_curl
    unset STO01_MONITOR_NOTIFY_CMD
    write_conf "$CONF24" 24 'SMTP_HOST=smtp.test' 'SMTP_PORT=2525' 'MAIL_FROM=mon@x.test' 'MAIL_TO="a@x.test b@x.test"'
    step quick "$FX/degraded.txt"
    check "rc 0" eq "$RC" 0
    check "relay url" has "$T/curl.log" "smtp://smtp.test:2525"
    check "mail-from" has_line "$T/curl.log" "mon@x.test"
    check "two recipients" eq "$(grep -c '^--mail-rcpt$' "$T/curl.log")" 2
    check "To header" has "$T/curl.upload" "To: a@x.test, b@x.test"
    check "Subject header" has "$T/curl.upload" "Subject: =?UTF-8?B?"
    check "Date header" has "$T/curl.upload" "Date: "
    sed '1,/^.$/d' "$T/curl.upload" | tr -d '\r' | base64 -d > "$T/body.txt"
    check "body" has "$T/body.txt" "[sto01] $RED "
    end
}

t_ssh() {
    begin "ssh fetch: success, failure message, timeout"
    cat > "$T/bin/ssh" <<'EOF'
#!/bin/bash
printf '%s\n' "$@" > "$FAKE_SSH_LOG"
if [ -n "${FAKE_SSH_SLEEP:-}" ]; then exec sleep "$FAKE_SSH_SLEEP"; fi
if [ -n "${FAKE_SSH_FAIL:-}" ]; then echo "ssh: connect to host x port 22: Connection timed out" >&2; exit 255; fi
cat "$FAKE_SSH_OUT"
EOF
    chmod +x "$T/bin/ssh"
    export FAKE_SSH_LOG="$T/ssh.log" FAKE_SSH_OUT="$FX/degraded.txt"
    unset FAKE_SSH_FAIL FAKE_SSH_SLEEP
    PATH="$T/bin:$OLDPATH"
    clear_out
    mon --mode full
    check "rc 0" eq "$RC" 0
    check "problem alerted" has "$(msgfile 1)" "$RED unit:u1"
    check "BatchMode" has "$T/ssh.log" "BatchMode=yes"
    check "strict host key" has "$T/ssh.log" "StrictHostKeyChecking=yes"
    check "mode passed" has_line "$T/ssh.log" "full"
    export FAKE_SSH_FAIL=1
    clear_out
    mon
    mon
    check "unreachable alert" has "$(msgfile 1)" "unreachable (2 consecutive failed runs): ssh exit 255: ssh: connect to host x port 22: Connection timed out"
    unset FAKE_SSH_FAIL
    export FAKE_SSH_SLEEP=5
    write_conf "$CONF24" 24 'SSH_TIMEOUT=1'
    rm -rf "${STATE:?}"
    clear_out
    mon
    mon
    check "timeout alert" has "$(msgfile 1)" "ssh timed out after 1s"
    unset FAKE_SSH_SLEEP
    end
}

t_cli() {
    begin "command line and config handling"
    "$MON" --bogus > "$T/stdout" 2> "$T/stderr"
    check "unknown option: rc 2" eq "$?" 2
    "$MON" --mode weekly > "$T/stdout" 2> "$T/stderr"
    check "bad mode: rc 2" eq "$?" 2
    "$MON" -h > "$T/stdout" 2> "$T/stderr"
    check "help: rc 0" eq "$?" 0
    check "help text" has "$T/stdout" "--dry-run"
    mon --dry-run --input "$T/does-not-exist.txt"
    check "unreadable input: rc 2" eq "$RC" 2
    chmod 644 "$CONF24"
    mon --dry-run --input "$FX/healthy.txt"
    check "group/world-readable config warns" has "$T/stderr" "accessible by group/others"
    check "but still runs" eq "$RC" 0
    printf 'SUMMARY_HOUR=abc\n' > "$T/bad.conf"
    "$MON" --config "$T/bad.conf" --dry-run --input "$FX/healthy.txt" > "$T/stdout" 2> "$T/stderr"
    check "bad number in config: rc 1" eq "$?" 1
    end
}

t_healthy_first_run
t_problem_diff
t_changed_text
t_pool_problems
t_bbu_failure
t_smart_increase
t_smart_health_carried
t_alarm_seeding
t_info_in_summary
t_reboot_event
t_parse_failure
t_unreachable
t_recovery_before_threshold
t_summary_trigger
t_dry_run
t_real_run
t_all_notifiers_fail
t_test_flag
t_no_notifier
t_split_message
t_telegram
t_email
t_ssh
t_cli

echo
if [ "$FAILS" -eq 0 ]; then
    echo "all $NCASE cases passed"
    exit 0
fi
echo "$FAILS of $NCASE cases FAILED"
exit 1
