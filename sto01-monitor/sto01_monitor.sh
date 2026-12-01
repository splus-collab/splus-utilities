#!/bin/bash
# sto01_monitor.sh - storage-health poller for sto01 (3ware 9750 + ZFS).
#
# Runs on the monitoring host ("supervisor"). Fetches the report printed by
# sto1health.sh over SSH, compares it with the state of the previous run and sends
# Telegram (and optionally e-mail) messages for new/resolved problems, one-shot
# events and a daily summary.
# Needs: bash >= 4.2, ssh, curl, flock, timeout, awk (mawk is enough).
#
# Testing hook (not for production): if STO01_MONITOR_NOTIFY_CMD is set, it
# replaces Telegram and e-mail. It must name one executable; it is run once per
# message chunk as  "$STO01_MONITOR_NOTIFY_CMD" CHUNKFILE  and a non-zero exit
# status counts as a failed delivery.

set -u
export LC_ALL=C

PREFIX="[sto01] "
RED=$'\xf0\x9f\x94\xb4'                # red circle
OKM=$'\xe2\x9c\x85'                    # check mark
WARN=$'\xe2\x9a\xa0\xef\xb8\x8f'       # warning sign + variation selector
TAB=$'\t'
ALARM_KEEP=500
INFO_KEEP=200
BOOT_JITTER=60                         # seconds; kern.boottime moves slightly on clock steps

CONFIG="$HOME/.config/sto01-monitor.conf"
MODE=quick
DRY_RUN=0
DO_TEST=0
INPUT=""

WORK=""
STATE_TMP=""
NOTIFIERS=""

# ---------------------------------------------------------------- logging

ts() { date '+%Y-%m-%dT%H:%M:%S'; }
log() { printf '%s %s\n' "$(ts)" "$*"; }
log_err() { printf '%s %s\n' "$(ts)" "$*" >&2; }
die() { log_err "$*"; exit 1; }

usage() {
    cat <<'EOF'
usage: sto01_monitor.sh [-h] [--config FILE] [--mode {quick,full}] [--dry-run]
                        [--test] [--input FILE]

sto01 storage-health poller

  --config FILE      config file (default ~/.config/sto01-monitor.conf)
  --mode MODE        quick (default) or full (adds SMART of every disk)
  --dry-run          print messages instead of sending; do not write state
  --test             send a test message to every configured notifier and exit
  --input FILE       parse a saved sto1health.sh output instead of using SSH
  -h, --help         show this help
EOF
}

usage_err() {
    printf 'sto01_monitor.sh: error: %s\n' "$1" >&2
    usage >&2
    exit 2
}

cleanup() {
    if [ -n "$STATE_TMP" ]; then rm -rf "$STATE_TMP"; fi
    if [ -n "$WORK" ]; then rm -rf "$WORK"; fi
}

# ----------------------------------------------------------------- config

expand_tilde() {
    case $1 in
        "~") printf '%s' "$HOME" ;;
        "~/"*) printf '%s' "$HOME/${1#"~/"}" ;;
        *) printf '%s' "$1" ;;
    esac
}

is_uint() {
    case $1 in
        ''|*[!0-9]*) return 1 ;;
        *) return 0 ;;
    esac
}

is_num() {
    local re='^([0-9]+\.?[0-9]*|\.[0-9]+)$'
    [[ $1 =~ $re ]]
}

load_config() {
    STO01_HOST=sto01.example.org
    STO01_USER=root
    STO01_KEY='~/.ssh/sto01_monitor'
    SSH_TIMEOUT=300
    POOL_CAP_WARN=85
    UNREACHABLE_AFTER=2
    SUMMARY_HOUR=8
    TELEGRAM_BOT_TOKEN=""
    TELEGRAM_CHAT_ID=""
    SMTP_HOST=""
    SMTP_PORT=25
    MAIL_FROM=""
    MAIL_TO=""
    STATE_DIR='~/.local/state/sto01-monitor'
    local path perm
    path=$(expand_tilde "$CONFIG")
    if [ -f "$path" ]; then
        perm=$(stat -c '%a' "$path" 2>/dev/null)
        if [ -n "$perm" ] && [ $(( 8#$perm & 8#077 )) -ne 0 ]; then
            log_err "warning: config $path is accessible by group/others (chmod 600; it holds the bot token)"
        fi
        # shellcheck disable=SC1090
        . "$path" || die "cannot load config $path"
    else
        log_err "config $path not found, using defaults"
    fi
    is_uint "$SSH_TIMEOUT" || die "config: SSH_TIMEOUT must be a whole number"
    is_uint "$UNREACHABLE_AFTER" || die "config: UNREACHABLE_AFTER must be a whole number"
    is_uint "$SUMMARY_HOUR" || die "config: SUMMARY_HOUR must be a whole number"
    is_num "$POOL_CAP_WARN" || die "config: POOL_CAP_WARN must be a number"
    SSH_TIMEOUT=$((10#$SSH_TIMEOUT))
    UNREACHABLE_AFTER=$((10#$UNREACHABLE_AFTER))
    SUMMARY_HOUR=$((10#$SUMMARY_HOUR))
    [ -n "$SMTP_PORT" ] || SMTP_PORT=25
    STO01_KEY=$(expand_tilde "$STO01_KEY")
    STATE_DIR=$(expand_tilde "$STATE_DIR")
}

build_notifiers() {
    NOTIFIERS=""
    if [ -n "${STO01_MONITOR_NOTIFY_CMD:-}" ]; then
        NOTIFIERS="testhook"
        return
    fi
    if [ -n "$TELEGRAM_BOT_TOKEN" ] && [ -n "$TELEGRAM_CHAT_ID" ]; then
        NOTIFIERS="telegram"
    fi
    if [ -n "$SMTP_HOST" ] && [ -n "$MAIL_FROM" ] && [ -n "${MAIL_TO//[[:space:],]/}" ]; then
        NOTIFIERS="${NOTIFIERS:+$NOTIFIERS }email"
    fi
}

# -------------------------------------------------------------- notifiers

# split_message FILE DIR: writes DIR/chunk.NNN, each at most 4000 bytes, cut on
# line boundaries (a single longer line is cut at 4000 bytes).
split_message() {
    awk -v limit=4000 -v dir="$2" '
    function emit(s,   fn) {
        n++
        fn = sprintf("%s/chunk.%03d", dir, n)
        printf "%s", s > fn
        close(fn)
    }
    {
        line = $0
        while (length(line) > limit) {
            if (cur != "") { emit(cur); cur = "" }
            emit(substr(line, 1, limit))
            line = substr(line, limit + 1)
        }
        if (cur != "" && length(cur) + 1 + length(line) > limit) { emit(cur); cur = line }
        else if (cur != "") cur = cur "\n" line
        else cur = line
    }
    END { if (cur != "" || n == 0) emit(cur) }' "$1"
}

send_testhook() {
    if ! "$STO01_MONITOR_NOTIFY_CMD" "$1"; then
        log_err "notifier testhook failed: $STO01_MONITOR_NOTIFY_CMD exited non-zero"
        return 1
    fi
    return 0
}

send_telegram() {
    local cfg resp rc desc
    cfg=$(mktemp "$WORK/curlcfg.XXXXXX") || { log_err "notifier telegram failed: cannot create temp file"; return 1; }
    chmod 600 "$cfg"
    # the token goes into a private config file, never onto the command line (ps)
    printf 'url = "https://api.telegram.org/bot%s/sendMessage"\n' "$TELEGRAM_BOT_TOKEN" > "$cfg"
    resp=$(curl -sS --max-time 30 --config "$cfg" \
        --data-urlencode "chat_id=$TELEGRAM_CHAT_ID" \
        --data-urlencode "text@$1" 2>&1)
    rc=$?
    rm -f "$cfg"
    resp=${resp//"$TELEGRAM_BOT_TOKEN"/<token>}
    if [ "$rc" -ne 0 ]; then
        log_err "notifier telegram failed: curl exit $rc: $resp"
        return 1
    fi
    if printf '%s' "$resp" | grep -Eq '"ok"[[:space:]]*:[[:space:]]*true'; then
        return 0
    fi
    desc=$(printf '%s' "$resp" | sed -n 's/.*"description"[[:space:]]*:[[:space:]]*"\([^"]*\)".*/\1/p')
    log_err "notifier telegram failed: telegram API: ${desc:-$resp}"
    return 1
}

send_email() {
    local msg first subj b64 to_hdr r out
    local -a args
    msg=$(mktemp "$WORK/mail.XXXXXX") || { log_err "notifier email failed: cannot create temp file"; return 1; }
    first=$(head -n 1 "$1")
    subj=${first:0:100}
    b64=$(printf '%s' "$subj" | base64 | tr -d '\n')
    to_hdr=""
    args=(-sS --max-time 30 --url "smtp://$SMTP_HOST:$SMTP_PORT" --mail-from "$MAIL_FROM")
    # shellcheck disable=SC2086
    for r in ${MAIL_TO//,/ }; do
        to_hdr="${to_hdr:+$to_hdr, }$r"
        args+=(--mail-rcpt "$r")
    done
    args+=(--upload-file "$msg")
    {
        printf 'From: %s\r\n' "$MAIL_FROM"
        printf 'To: %s\r\n' "$to_hdr"
        printf 'Subject: =?UTF-8?B?%s?=\r\n' "$b64"
        printf 'Date: %s\r\n' "$(date -R)"
        printf 'MIME-Version: 1.0\r\n'
        printf 'Content-Type: text/plain; charset=UTF-8\r\n'
        printf 'Content-Transfer-Encoding: base64\r\n\r\n'
        base64 "$1" | sed 's/$/\r/'
    } > "$msg"
    if ! out=$(curl "${args[@]}" 2>&1); then
        log_err "notifier email failed: $out"
        rm -f "$msg"
        return 1
    fi
    rm -f "$msg"
    return 0
}

# send_all: sends every message file in $MSGDIR to every notifier. Sets
# SENT_GOOD to the number of notifiers that delivered everything; a failing
# notifier never stops the others.
send_all() {
    local nt ok f c chunkdir="$WORK/chunks"
    SENT_GOOD=0
    for nt in $NOTIFIERS; do
        ok=1
        for f in "$MSGDIR"/*; do
            [ -e "$f" ] || continue
            rm -rf "$chunkdir"
            mkdir -p "$chunkdir"
            split_message "$f" "$chunkdir"
            for c in "$chunkdir"/chunk.*; do
                if ! "send_$nt" "$c"; then ok=0; break; fi
            done
            [ "$ok" -eq 1 ] || break
        done
        if [ "$ok" -eq 1 ]; then SENT_GOOD=$((SENT_GOOD + 1)); fi
    done
}

# ---------------------------------------------------------------- fetching

# fetch_ssh: writes the report to $RAW; sets FETCH_ERR (empty on success).
fetch_ssh() {
    FETCH_ERR=""
    local rc last errfile="$WORK/ssh.err"
    if ! command -v ssh >/dev/null 2>&1; then
        FETCH_ERR="cannot run ssh: not found"
        return
    fi
    timeout -k 10 "$SSH_TIMEOUT" ssh -o BatchMode=yes -o ConnectTimeout=10 \
        -o StrictHostKeyChecking=yes -i "$STO01_KEY" \
        "$STO01_USER@$STO01_HOST" "$MODE" > "$RAW" 2> "$errfile" < /dev/null
    rc=$?
    case $rc in
        0) return ;;
        124|137) FETCH_ERR="ssh timed out after ${SSH_TIMEOUT}s"; return ;;
    esac
    last=$(sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//' -e '/^$/d' "$errfile" | tail -n 1)
    FETCH_ERR="ssh exit $rc: ${last:-no stderr}"
}

# ----------------------------------------------------------------- parsing
# Every do_* parser takes the section file (and extras), runs one awk program
# that writes tagged lines to $RES and hands them to consume. Tags:
#   ERR reason          section cannot be parsed (nothing else is used)
#   P key msg           problem
#   E msg               one-shot event
#   U id type status    unit (summary)      M port model   disk model
#   L name health cap   pool (summary)      S name scan    scan line (summary)
#   SEED/NEW line       alarm bookkeeping   I line         INFO alarm
#   R port attr raw     SMART raw value

# split_sections: splits $RAW into $SECDIR/s_<name> files, an INDEX of section
# names in order and a COMPLETE marker when "==== end ====" was seen.
split_sections() {
    rm -rf "$SECDIR"
    mkdir -p "$SECDIR"
    : > "$SECDIR/INDEX"
    awk -v dir="$SECDIR" '
    {
        line = $0
        sub(/\r$/, "", line)
        gsub(/\t/, " ", line)
        if (line ~ /^==== .+ ====[ \t]*$/) {
            if (cur != "") { close(cur); cur = "" }
            name = line
            sub(/^==== /, "", name)
            sub(/ ====[ \t]*$/, "", name)
            if (name == "end") { complete = 1; exit }
            f = name
            gsub(/[^A-Za-z0-9_.-]/, "_", f)
            cur = dir "/s_" f
            printf "" > cur
            if (!(name in seen)) { seen[name] = 1; print name > (dir "/INDEX") }
            next
        }
        if (cur != "") print line > cur
    }
    END { if (complete) printf "" > (dir "/COMPLETE") }' "$RAW"
}

secfile() { printf '%s/s_%s' "$SECDIR" "${1// /_}"; }

setp() { printf '%s\t%s\n' "$1" "${2//$TAB/ }" >> "$PROB_RAW"; }
add_event() { printf '%s\n' "$1" >> "$EVENTS"; }

# consume RESULTFILE: returns 1 and sets PARSE_ERR when the file has an ERR line.
consume() {
    local tag a b c errline
    errline=$(grep -m 1 "^ERR$TAB" "$1")
    if [ -n "$errline" ]; then
        PARSE_ERR=${errline#ERR"$TAB"}
        return 1
    fi
    while IFS=$TAB read -r tag a b c; do
        case $tag in
            P) setp "$a" "$b" ;;
            E) add_event "$a" ;;
            U) printf '%s\t%s\t%s\n' "$a" "$b" "$c" >> "$INFO_UNITS" ;;
            M) printf '%s\t%s\n' "$a" "$b" >> "$MODELS" ;;
            L) printf '%s\t%s\t%s\n' "$a" "$b" "$c" >> "$INFO_POOLS" ;;
            S) printf '%s\t%s\n' "$a" "$b" >> "$INFO_SCANS" ;;
            SEED|NEW) printf '%s\n' "$a" >> "$NEW/alarms_seen.txt" ;;
            I) printf '%s\n' "$a" >> "$NEW/info_alarms.txt" ;;
            R) printf '%s\t%s\t%s\n' "$a" "$b" "$c" >> "$SMART_OBS" ;;
        esac
    done < "$1"
    return 0
}

# carry KIND: copies the previous problems owned by KIND into the new set, so a
# section that cannot be parsed never looks like a recovery.
carry() {
    awk -F'\t' -v kind="$1" '
    {
        k = $1
        if (kind == "tw_units" && (k ~ /^unit:/ || k ~ /^port:/)) print
        else if (kind == "tw_bbu" && k == "bbu") print
        else if (kind == "zpool_list" && k ~ /^pool:/ && (k ~ /:health$/ || k ~ /:cap$/)) print
        else if (kind == "zpool_status" && k ~ /^pool:/ && (k ~ /:errors$/ || k ~ /:vdev$/)) print
        else if (kind == "smart" && k ~ /^smart:/) print
    }' "$OLD/problems.tsv" >> "$PROB_RAW"
}

fmt_epoch() { date -d "@$1" '+%Y-%m-%d %H:%M:%S'; }

do_boot() {
    local sec diff
    sec=$(awk '
    {
        if (match($0, /sec[ \t]*=[ \t]*[0-9]+/)) {
            s = substr($0, RSTART, RLENGTH)
            sub(/^sec[ \t]*=[ \t]*/, "", s)
            print s
            exit
        }
    }' "$1")
    if [ -z "$sec" ]; then
        PARSE_ERR="no 'sec = N' in kern.boottime output"
        return 1
    fi
    sec=$((10#$sec))
    if [ -n "$boottime" ]; then
        diff=$((sec - boottime))
        [ "$diff" -ge 0 ] || diff=$((-diff))
        if [ "$diff" -gt "$BOOT_JITTER" ]; then
            add_event "$WARN sto01 rebooted: boot time changed $(fmt_epoch "$boottime") -> $(fmt_epoch "$sec")"
        fi
    fi
    boottime=$sec
    return 0
}

do_units() {
    awk '
    {
        line = $0
        sub(/^[ \t]+/, "", line)
        sub(/[ \t]+$/, "", line)
        n = split(line, f, /[ \t]+/)
        if (n >= 3 && f[1] ~ /^u[0-9]+$/) {
            nu++
            st = toupper(f[3])
            rc = (n >= 4) ? f[4] : "-"
            vim = (n >= 5) ? f[5] : "-"
            out = out "U\t" f[1] "\t" f[2] "\t" f[3] "\n"
            if (st != "OK" && st != "VERIFYING") {
                prog = ""
                if (rc != "-") prog = rc
                if (vim != "-") prog = (prog == "" ? vim : prog " " vim)
                msg = "unit " f[1] " (" f[2] ") status " f[3]
                if (prog != "") msg = msg " " prog
                out = out "P\tunit:" f[1] "\t" msg "\n"
            }
            next
        }
        if (n >= 3 && f[1] ~ /^p[0-9]+$/) {
            model = ""
            if (match(line, /\/c[0-9]+\/[^ \t]+[ \t]+/)) model = substr(line, RSTART + RLENGTH)
            out = out "M\t" f[1] "\t" model "\n"
            st = toupper(f[2])
            if (st != "OK" && st != "NOT-PRESENT") {
                msg = "port " f[1] " status " f[2] " (unit " f[3]
                if (model != "") msg = msg ", " model
                out = out "P\tport:" f[1] "\t" msg ")\n"
            }
        }
    }
    END {
        if (nu == 0) print "ERR\tno unit lines found"
        else printf "%s", out
    }' "$1" > "$RES"
    consume "$RES"
}

do_alarms() {
    local seeded=0
    if [ -s "$OLD/alarms_seen.txt" ]; then seeded=1; fi
    awk -v seeded="$seeded" -v W="$WARN" '
    FILENAME == ARGV[1] { S[$0] = 1; next }
    {
        line = $0
        sub(/^[ \t]+/, "", line)
        sub(/[ \t]+$/, "", line)
        low = tolower(line)
        if (low !~ /^c[0-9]+[ \t]+\[[^]]*\][ \t]+(info|warning|error)[ \t]+[^ \t]/) next
        s = low
        sub(/^c[0-9]+[ \t]+\[[^]]*\][ \t]+/, "", s)
        sev = s
        sub(/[ \t].*$/, "", sev)
        sev = toupper(sev)
        if (!seeded) { out = out "SEED\t" line "\n"; next }
        if (line in S) next
        S[line] = 1
        out = out "NEW\t" line "\n"
        if (sev == "INFO") out = out "I\t" line "\n"
        else out = out "E\t" W " tw_cli alarm: " line "\n"
    }
    END { printf "%s", out }' "$OLD/alarms_seen.txt" "$1" > "$RES"
    consume "$RES" || return 1
    tail -n "$ALARM_KEEP" "$NEW/alarms_seen.txt" > "$WORK/trim.tmp" && mv -f "$WORK/trim.tmp" "$NEW/alarms_seen.txt"
    tail -n "$INFO_KEEP" "$NEW/info_alarms.txt" > "$WORK/trim.tmp" && mv -f "$WORK/trim.tmp" "$NEW/info_alarms.txt"
    return 0
}

do_bbu() {
    awk '
    NF == 0 { next }
    $1 == "Name" {
        j = 0
        for (i = 1; i <= NF; i++) if ($i == "Status") { j = i; break }
        if (j) { idx = j; hdr = 1; next }
    }
    hdr && tolower($1) ~ /^bbu/ && NF >= idx {
        if (toupper($idx) != "OK") print "P\tbbu\tBBU status " $idx
        exit
    }
    match($0, /^[ \t]*(BBU[ \t]+)?Status[ \t]*=[ \t]*[^ \t]+/) {
        s = substr($0, RSTART, RLENGTH)
        sub(/^[ \t]*(BBU[ \t]+)?Status[ \t]*=[ \t]*/, "", s)
        if (toupper(s) != "OK") print "P\tbbu\tBBU status " s
        exit
    }' "$1" > "$RES"
    consume "$RES"
}

do_pool_list() {
    awk -v thr="$POOL_CAP_WARN" '
    NF == 6 {
        c = $5
        sub(/%+$/, "", c)
        if (c !~ /^([0-9]+\.?[0-9]*|\.[0-9]+)$/) next
        np++
        cap = c + 0
        out = out "L\t" $1 "\t" $6 "\t" sprintf("%g", cap) "\n"
        if ($6 != "ONLINE") out = out "P\tpool:" $1 ":health\tpool " $1 " health " $6 "\n"
        if (cap >= thr + 0) out = out sprintf("P\tpool:%s:cap\tpool %s at %g%% capacity (warn at %g%%)\n", $1, $1, cap, thr + 0)
    }
    END {
        if (np == 0) print "ERR\tno pool lines found"
        else printf "%s", out
    }' "$1" > "$RES"
    consume "$RES"
}

do_pool_status() {
    awk '
    function trim(s) { sub(/^[ \t]+/, "", s); sub(/[ \t]+$/, "", s); return s }
    {
        line = $0
        if (match(line, /^[ \t]*pool:[ \t]*[^ \t]+/)) {
            s = substr(line, RSTART, RLENGTH)
            sub(/^[ \t]*pool:[ \t]*/, "", s)
            if (!(s in seen)) { seen[s] = 1; order[++np] = s }
            scan[s] = ""; perr[s] = ""; bad[s] = ""
            cur = s
            intable = 0
            next
        }
        if (cur == "") next
        s2 = trim(line)
        if (s2 == "") intable = 0
        else if (substr(s2, 1, 5) == "scan:") scan[cur] = trim(substr(s2, 6))
        else if (substr(s2, 1, 7) == "errors:") { perr[cur] = trim(substr(s2, 8)); intable = 0 }
        else if (s2 ~ /^NAME[ \t]+STATE[ \t]+READ[ \t]+WRITE[ \t]+CKSUM/) intable = 1
        else if (intable) {
            n = split(s2, r, /[ \t]+/)
            if (n >= 5 && r[3] ~ /^[0-9]/) {
                if (r[3] != "0" || r[4] != "0" || r[5] != "0") {
                    item = r[1] " R" r[3] " W" r[4] " C" r[5]
                    bad[cur] = (bad[cur] == "" ? item : bad[cur] ", " item)
                }
            }
        }
    }
    END {
        if (np == 0) { print "ERR\tno pool blocks found"; exit }
        for (i = 1; i <= np; i++) {
            nm = order[i]
            print "S\t" nm "\t" scan[nm]
            if (perr[nm] != "" && perr[nm] != "No known data errors") print "P\tpool:" nm ":errors\t" perr[nm]
            if (bad[nm] != "") print "P\tpool:" nm ":vdev\tpool " nm " vdev errors: " bad[nm]
        }
    }' "$1" > "$RES"
    consume "$RES"
}

model_of() { awk -F'\t' -v p="$1" '$1 == p { print $2; exit }' "$MODELS"; }

do_smart() {
    local model
    model=$(model_of "$2")
    awk -v port="$2" -v model="$model" -v W="$WARN" '
    function trim(s) { sub(/^[ \t]+/, "", s); sub(/[ \t]+$/, "", s); return s }
    BEGIN {
        nm["5"] = "Reallocated_Sector_Ct"
        nm["187"] = "Reported_Uncorrect"
        nm["197"] = "Current_Pending_Sector"
        nm["198"] = "Offline_Uncorrectable"
        nm["199"] = "UDMA_CRC_Error_Count"
        split("187 197 198 199 5", ids, " ")
    }
    FILENAME == ARGV[1] {
        split($0, t, "\t")
        if (t[1] == port) base[t[2]] = t[3]
        next
    }
    {
        if (first == "" && $0 !~ /^[ \t]*$/) first = trim($0)
        if (match($0, /overall-health self-assessment test result:[ \t]*[^ \t]+/)) {
            h = substr($0, RSTART, RLENGTH)
            sub(/^.*result:[ \t]*/, "", h)
            health = h
            hs = 1
            next
        }
        if (NF >= 10 && $1 ~ /^[0-9]+$/ && $3 ~ /^0x[0-9a-fA-F]+$/ && $4 ~ /^[0-9]+$/ && $5 ~ /^[0-9]+$/ && $6 ~ /^[0-9]+$/ && $10 ~ /^[0-9]/) {
            match($10, /^[0-9]+/)
            r = substr($10, 1, RLENGTH)
            sub(/^0+/, "", r)
            if (r == "") r = "0"
            attr[$1] = r
        }
    }
    END {
        label = port
        if (model != "") label = port " (" model ")"
        if (health != "PASSED") {
            if (!hs) detail = "result missing: " substr((first == "" ? "no output" : first), 1, 100)
            else detail = health
            printf "P\tsmart:%s:health\tSMART health %s on %s\n", port, detail, label
        }
        for (i = 1; i <= 5; i++) {
            a = ids[i]
            if (!(a in attr)) continue
            if ((a in base) && attr[a] + 0 > base[a] + 0)
                printf "E\t%s SMART %s: %s (%s) raw %s -> %s\n", W, label, nm[a], a, base[a], attr[a]
            printf "R\t%s\t%s\t%s\n", port, a, attr[a]
        }
    }' "$OLD/smart.tsv" "$1" > "$RES"
    consume "$RES"
}

# merge_smart: new smart.tsv = this run's values + previous rows not seen this run
merge_smart() {
    awk -F'\t' '
    FILENAME == ARGV[1] { O[$1 "\t" $2] = 1; print; next }
    !(($1 "\t" $2) in O) { print }' "$SMART_OBS" "$OLD/smart.tsv" \
        | sort -t "$TAB" -k1,1 -k2,2 > "$NEW/smart.tsv"
}

# guarded NAME FN [ARGS...]: runs FN on section NAME; a missing or unparsable
# section becomes a parse:NAME problem and keeps that section's old problems.
guarded() {
    local name=$1 fn=$2 file
    shift 2
    file=$(secfile "$name")
    PARSE_ERR=""
    if [ ! -f "$file" ]; then
        PARSE_ERR="section missing"
    elif ! "$fn" "$file" "$@"; then
        [ -n "$PARSE_ERR" ] || PARSE_ERR="parse error"
    fi
    if [ -n "$PARSE_ERR" ]; then
        setp "parse:$name" "cannot parse section: ValueError: $PARSE_ERR"
        case $name in
            tw_units|tw_bbu|zpool_list|zpool_status) carry "$name" ;;
        esac
    fi
}

# ------------------------------------------------------------------- state

is_date() {
    local re='^[0-9]{4}-[0-9]{2}-[0-9]{2}$'
    [[ $1 =~ $re ]]
}

load_state() {
    local f k v
    boottime=""
    fail_count=0
    unreachable_alerted=0
    last_summary_date=""
    checks_ok=0
    checks_failed=0
    mkdir -p "$OLD" "$NEW"
    for f in problems.tsv alarms_seen.txt smart.tsv info_alarms.txt; do
        if [ -f "$STATE_DIR/$f" ] && cp "$STATE_DIR/$f" "$OLD/$f" 2>/dev/null; then
            :
        else
            : > "$OLD/$f"
        fi
    done
    if [ -f "$STATE_DIR/scalars.env" ]; then
        while IFS='=' read -r k v; do
            case $k in
                boottime) if is_uint "$v"; then boottime=$((10#$v)); fi ;;
                fail_count) if is_uint "$v"; then fail_count=$((10#$v)); fi ;;
                unreachable_alerted) if [ "$v" = 1 ]; then unreachable_alerted=1; fi ;;
                last_summary_date) if is_date "$v"; then last_summary_date=$v; fi ;;
                checks_ok) if is_uint "$v"; then checks_ok=$((10#$v)); fi ;;
                checks_failed) if is_uint "$v"; then checks_failed=$((10#$v)); fi ;;
            esac
        done < "$STATE_DIR/scalars.env"
    fi
    cp "$OLD"/* "$NEW"/
}

write_scalars() {
    printf 'boottime=%s\n' "$boottime"
    printf 'fail_count=%s\n' "$fail_count"
    printf 'unreachable_alerted=%s\n' "$unreachable_alerted"
    printf 'last_summary_date=%s\n' "$last_summary_date"
    printf 'checks_ok=%s\n' "$checks_ok"
    printf 'checks_failed=%s\n' "$checks_failed"
}

# save_state: all files are written into a temp dir inside STATE_DIR first, then
# moved into place one by one.
save_state() {
    local f
    mkdir -p "$STATE_DIR" || return 1
    STATE_TMP=$(mktemp -d "$STATE_DIR/.new.XXXXXX") || return 1
    write_scalars > "$NEW/scalars.env"
    cp "$NEW"/* "$STATE_TMP"/ || return 1
    for f in problems.tsv alarms_seen.txt smart.tsv info_alarms.txt scalars.env; do
        mv -f "$STATE_TMP/$f" "$STATE_DIR/$f" || return 1
    done
    rmdir "$STATE_TMP"
    STATE_TMP=""
    return 0
}

# ---------------------------------------------------------------- analysis

addmsg() {
    MSGN=$((MSGN + 1))
    printf '%s%s' "$PREFIX" "$1" > "$MSGDIR/$(printf '%03d' "$MSGN")"
}

analyse() {
    local nm port nsmart=0 re='^smart (p[0-9]+)$'
    : > "$PROB_RAW"
    : > "$EVENTS"
    : > "$MODELS"
    : > "$SMART_OBS"
    rm -f "$INFO_UNITS" "$INFO_POOLS" "$INFO_SCANS"
    guarded boottime do_boot
    guarded tw_units do_units
    guarded tw_alarms do_alarms
    guarded tw_bbu do_bbu
    guarded zpool_list do_pool_list
    guarded zpool_status do_pool_status
    if [ "$MODE" = full ]; then
        while IFS= read -r nm; do
            if [[ $nm =~ $re ]]; then
                port=${BASH_REMATCH[1]}
                nsmart=$((nsmart + 1))
                guarded "$nm" do_smart "$port"
            fi
        done < "$SECDIR/INDEX"
    fi
    if [ "$nsmart" -gt 0 ]; then
        merge_smart
    else
        # quick run (or full run without SMART sections): SMART state is unchanged
        carry smart
    fi
    # later lines win, then sort by key
    tac "$PROB_RAW" | awk -F'\t' '!s[$1]++' | sort -t "$TAB" -k1,1 > "$NEW/problems.tsv"
}

build_summary() {
    local sc np ni
    printf 'Daily summary %s\n' "$NOW_STAMP"
    if [ -f "$INFO_UNITS" ]; then
        awk -F'\t' 'BEGIN { printf "Units: " } { printf "%s%s %s %s", (NR > 1 ? ", " : ""), $1, $2, $3 } END { printf "\n" }' "$INFO_UNITS"
    else
        echo 'Units: unavailable'
    fi
    if [ -f "$INFO_POOLS" ]; then
        echo 'Pools:'
        sc="$INFO_SCANS"
        [ -f "$sc" ] || sc=/dev/null
        awk -F'\t' '
        FILENAME == ARGV[1] { scan[$1] = $2; next }
        {
            line = "  " $1 " " $2 " " $3 "% used"
            if (scan[$1] != "") line = line " | scan: " scan[$1]
            print line
        }' "$sc" "$INFO_POOLS"
    else
        echo 'Pools: unavailable'
    fi
    np=$(awk 'END { print NR }' "$NEW/problems.tsv")
    if [ "$np" -gt 0 ]; then
        echo "Open problems ($np):"
        awk -F'\t' '{ print "  " $1 ": " substr($0, length($1) + 2) }' "$NEW/problems.tsv"
    else
        echo 'Open problems: none'
    fi
    ni=$(awk 'END { print NR }' "$NEW/info_alarms.txt")
    if [ "$ni" -gt 0 ]; then
        echo "INFO alarms since last summary ($ni):"
        tail -n 20 "$NEW/info_alarms.txt" | sed 's/^/  /'
    else
        echo 'INFO alarms since last summary: none'
    fi
    echo "Checks since last summary: $checks_ok ok, $checks_failed failed"
}

# evaluate ERR: one monitoring step. Updates the state variables and $NEW,
# writes the messages to $MSGDIR.
evaluate() {
    local err=$1 difftxt
    MSGN=0
    if [ -z "$err" ]; then
        split_sections
        [ -f "$SECDIR/COMPLETE" ] || err="output truncated (no end marker)"
    fi
    if [ -n "$err" ]; then
        log_err "check failed: $err"
        checks_failed=$((checks_failed + 1))
        fail_count=$((fail_count + 1))
        if [ "$fail_count" -ge "$UNREACHABLE_AFTER" ] && [ "$unreachable_alerted" -eq 0 ]; then
            unreachable_alerted=1
            addmsg "$RED sto01 unreachable ($fail_count consecutive failed runs): $err"
        fi
        return
    fi

    checks_ok=$((checks_ok + 1))
    if [ "$unreachable_alerted" -eq 1 ]; then
        addmsg "$OKM sto01 reachable again after $fail_count failed runs"
        unreachable_alerted=0
    fi
    fail_count=0

    analyse
    difftxt="$WORK/diff.txt"
    awk -F'\t' -v R="$RED" -v K="$OKM" '
    FILENAME == ARGV[1] { O[$1] = substr($0, length($1) + 2); ok[++no] = $1; next }
    {
        N[$1] = 1
        if (!($1 in O)) print R " " $1 ": " substr($0, length($1) + 2)
    }
    END {
        for (i = 1; i <= no; i++)
            if (!(ok[i] in N)) print K " " ok[i] " resolved (was: " O[ok[i]] ")"
    }' "$OLD/problems.tsv" "$NEW/problems.tsv" > "$difftxt"
    cat "$EVENTS" >> "$difftxt"
    if [ -s "$difftxt" ]; then
        addmsg "$(cat "$difftxt")"
    fi

    if [ "$last_summary_date" != "$NOW_DATE" ] && [ "$NOW_HOUR" -ge "$SUMMARY_HOUR" ]; then
        addmsg "$(build_summary)"
        last_summary_date=$NOW_DATE
        : > "$NEW/info_alarms.txt"
        checks_ok=0
        checks_failed=0
    fi
}

# --------------------------------------------------------------------- CLI

run_test() {
    local n
    if [ -z "$NOTIFIERS" ]; then
        log_err "no notifier configured"
        return 2
    fi
    printf '%stest message from %s at %s' "$PREFIX" "${HOSTNAME:-$(uname -n)}" "$(ts)" > "$MSGDIR/001"
    send_all
    set -- $NOTIFIERS
    n=$#
    log "test: $SENT_GOOD of $n notifier(s) delivered"
    if [ "$SENT_GOOD" -eq "$n" ]; then return 0; fi
    return 1
}

run_once() {
    local err="" status f
    load_state
    if [ -n "$INPUT" ]; then
        if [ ! -f "$INPUT" ] || [ ! -r "$INPUT" ]; then
            log_err "cannot read $INPUT: not a readable file"
            return 2
        fi
        RAW=$INPUT
    else
        RAW="$WORK/raw.txt"
        fetch_ssh
        err=$FETCH_ERR
    fi
    NOW_DATE=$(date '+%Y-%m-%d')
    NOW_HOUR=$((10#$(date '+%H')))
    NOW_STAMP=$(date '+%Y-%m-%d %H:%M')
    evaluate "$err"
    if [ "$fail_count" -gt 0 ]; then
        status="run failed ($fail_count consecutive)"
    else
        status="run ok, mode $MODE, $(awk 'END { print NR }' "$NEW/problems.tsv") open problem(s)"
    fi
    if [ "$DRY_RUN" -eq 1 ]; then
        for f in "$MSGDIR"/*; do
            [ -e "$f" ] || continue
            cat "$f"
            printf '\n----------------------------------------\n'
        done
        log "dry-run: $status, $MSGN message(s), state not written"
        return 0
    fi
    if [ "$MSGN" -gt 0 ] && [ -n "$NOTIFIERS" ]; then
        send_all
        if [ "$SENT_GOOD" -eq 0 ]; then
            log_err "no notifier delivered; state not saved, will retry next run"
            return 1
        fi
    elif [ "$MSGN" -gt 0 ]; then
        log_err "no notifier configured; messages follow"
        for f in "$MSGDIR"/*; do
            [ -e "$f" ] || continue
            cat "$f"
            printf '\n'
        done
    fi
    if ! save_state; then
        log_err "cannot write state to $STATE_DIR"
        return 1
    fi
    log "$status, $MSGN message(s) sent"
    return 0
}

main() {
    while [ $# -gt 0 ]; do
        case $1 in
            --config) [ $# -ge 2 ] || usage_err "argument --config: expected one argument"; CONFIG=$2; shift 2 ;;
            --config=*) CONFIG=${1#--config=}; shift ;;
            --mode) [ $# -ge 2 ] || usage_err "argument --mode: expected one argument"; MODE=$2; shift 2 ;;
            --mode=*) MODE=${1#--mode=}; shift ;;
            --input) [ $# -ge 2 ] || usage_err "argument --input: expected one argument"; INPUT=$2; shift 2 ;;
            --input=*) INPUT=${1#--input=}; shift ;;
            --dry-run) DRY_RUN=1; shift ;;
            --test) DO_TEST=1; shift ;;
            -h|--help) usage; exit 0 ;;
            *) usage_err "unrecognized argument: $1" ;;
        esac
    done
    case $MODE in
        quick|full) ;;
        *) usage_err "argument --mode: invalid choice: '$MODE' (choose from quick, full)" ;;
    esac

    load_config
    build_notifiers

    WORK=$(mktemp -d "${TMPDIR:-/tmp}/sto01-monitor.XXXXXX") || die "cannot create a temp dir under ${TMPDIR:-/tmp}"
    trap cleanup EXIT
    trap 'exit 130' INT
    trap 'exit 143' TERM
    OLD="$WORK/old"
    NEW="$WORK/new"
    SECDIR="$WORK/sec"
    MSGDIR="$WORK/msgs"
    PROB_RAW="$WORK/prob.raw"
    EVENTS="$WORK/events.txt"
    MODELS="$WORK/models.tsv"
    INFO_UNITS="$WORK/info_units.tsv"
    INFO_POOLS="$WORK/info_pools.tsv"
    INFO_SCANS="$WORK/info_scans.tsv"
    SMART_OBS="$WORK/smart_obs.tsv"
    RES="$WORK/result.tsv"
    mkdir -p "$SECDIR" "$MSGDIR"
    MSGN=0

    if [ "$DO_TEST" -eq 1 ]; then
        run_test
        exit $?
    fi
    if [ "$DRY_RUN" -eq 1 ]; then
        run_once
        exit $?
    fi
    mkdir -p "$STATE_DIR" || die "cannot create state dir $STATE_DIR"
    # serialise runs: a long full run must not race the next quick run on the state
    exec 9> "$STATE_DIR/monitor.lock" || die "cannot open lock file in $STATE_DIR"
    flock 9
    run_once
    exit $?
}

main "$@"
