# sto01-monitor

Storage-health monitor for sto01 (FreeNAS 11.1, 3ware/LSI 9750-24i4e, ZFS pools `data`, `data2`, `freenas-boot`).
FreeNAS sees the 3ware units only as plain disks, so a degraded array raises no alert there. This monitor reads the controller and ZFS directly and sends Telegram (optionally e-mail) messages.

- `sto1health.sh` runs on sto01 as an SSH forced command (read-only) and prints sections delimited by `==== name ====`, ending with `==== end ====`.
- `sto01_monitor.sh` runs from cron on the monitoring host ("supervisor"): it fetches that report, compares it with its saved state, and sends messages only on change, plus a daily summary that doubles as a heartbeat.
- Requirements on supervisor: bash >= 4.2, curl, flock, timeout, awk (mawk is enough) and an ssh client; all are part of the Ubuntu base install. No python needed.

## Install

Copy this directory to supervisor first, so it sits at `~/sto01-monitor` there (for example `scp -r sto01-monitor <user>@<supervisor>:`). All supervisor commands below run from `~/sto01-monitor`.

### a. Key on supervisor

```
ssh-keygen -t ed25519 -f ~/.ssh/sto01_monitor -N '' -C sto01-monitor@supervisor
```

### b. Copy sto1health.sh to sto01 through the share

On supervisor (`/mnt/public` there is `/mnt/data/public` on sto01):

```
cp sto1health.sh /mnt/public/sto1health.sh
```

On sto01, as root:

```
mkdir -p /mnt/data/admin && install -o root -g wheel -m 0755 /mnt/data/public/sto1health.sh /mnt/data/admin/sto1health.sh && rm /mnt/data/public/sto1health.sh
```

The script must not stay under `public`: supervisor can write there, and root runs the script. Anyone who could modify the file there could run commands as root on sto01. `/mnt/data/admin` is writable by root only.

### c. Authorize the key (FreeNAS GUI)

Account -> Users -> root -> SSH Public Key. Keep the keys already in that field: the field replaces root's whole `authorized_keys`, so removing your own admin key there locks you out of root SSH. FreeNAS rewrites the file from its database at boot, so do not use `ssh-copy-id` or edit the file by hand: such a key works only until the next reboot. Add one line:

```
command="/mnt/data/admin/sto1health.sh",no-pty,no-port-forwarding,no-agent-forwarding,no-X11-forwarding ssh-ed25519 AAAA... sto01-monitor@supervisor
```

### d. Test

On supervisor, with `<sto01>` the address set as `STO01_HOST` in the config. The first ssh call asks to accept sto01's host key; the monitor uses `StrictHostKeyChecking=yes`, so this must be done once by hand.

```
ssh -i ~/.ssh/sto01_monitor root@<sto01> quick
ssh -i ~/.ssh/sto01_monitor root@<sto01> full
```

Both must end with `==== end ====`. Then install the monitor:

```
mkdir -p ~/.config
cp ~/sto01-monitor/monitor.conf.example ~/.config/sto01-monitor.conf
chmod 600 ~/.config/sto01-monitor.conf
```

Edit `~/.config/sto01-monitor.conf` (bot token, chat id), then:

```
~/sto01-monitor/sto01_monitor.sh --dry-run
~/sto01-monitor/sto01_monitor.sh --dry-run --mode full
~/sto01-monitor/sto01_monitor.sh --test
```

`--dry-run` prints the messages and writes no state. The first real run alerts on every problem that exists at that time (the stored problem set starts empty); existing controller alarms are recorded without alerting.

### e. Cron

`crontab -e` on supervisor:

```
*/15 * * * * $HOME/sto01-monitor/sto01_monitor.sh --mode quick >> $HOME/sto01-monitor/monitor.log 2>&1
30 6,18 * * * $HOME/sto01-monitor/sto01_monitor.sh --mode full >> $HOME/sto01-monitor/monitor.log 2>&1
```

Full runs are at 06:30 and 18:30, away from 00:02 when the controller runs its own daily SMART poll. Runs are serialised with a lock file, so a quick run that starts during a full run waits for it.

## What it alerts on

| Key / event | Condition |
|---|---|
| `unit:<uN>` | unit status other than OK or VERIFYING (DEGRADED, REBUILDING, INITIALIZING, INOPERABLE, ...) |
| `port:<pN>` | port status other than OK (NOT-PRESENT ports are ignored) |
| `bbu` | BBU status other than OK; no BBU or an error from tw_cli is not a problem |
| `pool:<name>:health` | pool health other than ONLINE |
| `pool:<name>:cap` | pool capacity at or above `POOL_CAP_WARN` |
| `pool:<name>:errors` | `errors:` line of `zpool status` is not `No known data errors` |
| `pool:<name>:vdev` | non-zero READ/WRITE/CKSUM on any vdev row |
| `smart:<pN>:health` | SMART overall health not PASSED (full runs only; kept unchanged on quick runs) |
| `parse:<section>` | a section of the report could not be parsed (previous problems of that section are kept) |
| unreachable | `UNREACHABLE_AFTER` consecutive failed runs (ssh error, timeout, or no end marker); one "reachable again" message on recovery |
| SMART event | raw value of attribute 5, 187, 197, 198 or 199 increased since the last full run (first observation is only a baseline) |
| alarm event | new WARNING/ERROR line in `tw_cli /c0 show alarms`; INFO lines go to the daily summary |
| reboot event | `kern.boottime` changed by more than 60 s |

Problems are tracked by key: a message is sent when a key appears (red) or disappears (check mark). A key whose text changes (for example rebuild progress) is not re-alerted. Pool `data` keeps reporting permanent errors until a scrub completes; that is alerted once, not on every run.

The daily summary (first successful run on a new local date at or after `SUMMARY_HOUR`) lists unit statuses, pools (health, capacity, scan line), open problems, INFO alarms since the last summary, and checks done and failed since then. If notifiers fail for a run, the state is not saved and the alert is retried on the next run. The state is a directory of small text files (`STATE_DIR` in the config, `~/.local/state/sto01-monitor` by default), together with the lock file that serialises runs.

## E-mail

The e-mail notifier (plain SMTP relay, no authentication, port 25 by default) will be enabled once the CTIO relay is ready: fill the `SMTP_HOST`, `SMTP_PORT`, `MAIL_FROM` and `MAIL_TO` variables in the config file (they are commented out in the example). Telegram keeps working in the meantime.

## Tests

```
bash sto01-monitor/tests/test_monitor.sh
```

No ssh or network is used; fixtures with sample `sto1health.sh` output are in `tests/fixtures/`.

Testing hook: if the environment variable `STO01_MONITOR_NOTIFY_CMD` names an executable, the monitor uses it instead of Telegram and e-mail and runs it once per message chunk as `$STO01_MONITOR_NOTIFY_CMD CHUNKFILE` (a non-zero exit counts as a failed delivery). The tests use it to collect the messages; do not set it in production.
