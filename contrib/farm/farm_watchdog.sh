#!/system/bin/sh
# GIMPS farm watchdog.
#
# Keeps governors / mprime / ddns-go / the AutoPrimeNet submit loop alive and
# rotates the log.  It does NOT submit anything itself: result submission is
# done by apn/apn_loop.sh (AutoPrimeNet, PrimeNet v5 API, report-only), which
# this watchdog restarts if it ever dies.
#
# Runs forever; started by boot.sh (or as an init service, see farm.rc).
PATH=/sbin:/vendor/bin:/system/sbin:/system/bin:/system/xbin
MP=/data/adb/mprime
FARM=$MP/farm1
LOG=$MP/watchdog.log

log() { echo "$(date '+%F %T') $*" >> $LOG; }

# --- singleton guard ---------------------------------------------------------
# The box's init has been observed to start several copies of this service at
# boot.  Only one copy may act; the others wait and take over when the active
# owner dies.  The lock is a directory (mkdir is atomic).  Waiting copies never
# exit, so init never enters a restart loop.
#
# A live pid is NOT proof that the owner is still a watchdog: the lock survives
# reboots, and the pid it records can be recycled by an unrelated service.
# That happened on 2026-11-24: the stale pid 280 became mediaserver, kill -0
# always succeeded, the waiter slept forever and the whole farm (mprime,
# ddns-go, apn_loop) stayed down for days after the reboot.  Verify that the
# process behind the recorded pid actually runs this script.
LOCK=$MP/.watchdog.lock
watchdog_pid_alive() {
    [ -n "$1" ] && kill -0 "$1" 2>/dev/null || return 1
    tr '\0' ' ' < /proc/$1/cmdline 2>/dev/null | grep -q 'farm_watchdog\.sh'
}
while true; do
    if mkdir "$LOCK" 2>/dev/null; then
        echo $$ > "$LOCK/pid"
        break
    fi
    owner=$(cat "$LOCK/pid" 2>/dev/null)
    if [ -z "$owner" ]; then
        # Owner is between mkdir and writing its pid: never steal this lock.
        sleep 5
        continue
    fi
    if watchdog_pid_alive "$owner"; then
        sleep 60
    else
        # Owner is gone, or its pid now belongs to an unrelated process.
        rm -rf "$LOCK"
        sleep 5
    fi
done

while true; do
    # --- governors (this box resets them occasionally) ---
    for c in 0 1 2 3; do
        g=$(cat /sys/devices/system/cpu/cpu$c/cpufreq/scaling_governor 2>/dev/null)
        [ "$g" != "performance" ] && echo performance > /sys/devices/system/cpu/cpu$c/cpufreq/scaling_governor 2>/dev/null
    done
    g=$(cat /sys/class/devfreq/dmc/governor 2>/dev/null)
    [ "$g" != "performance" ] && echo performance > /sys/class/devfreq/dmc/governor 2>/dev/null

    # --- optional USB auto-mount (box-local helper, absent on plain installs) ---
    if [ -f "$MP/usb-mount.sh" ]; then
        /system/bin/sh "$MP/usb-mount.sh" --once >/dev/null 2>&1 || true
    fi

    # --- ddns-go first, so the workstation can reach this box again as soon as
    #     possible after a reboot (only ddns-go is needed for remote access) ---
    #     Always start it through the ctl script: it passes "-c config.yaml
    #     -f 300 -dns 223.5.5.5" and logs to ddns-go.log.  A plain "./ddns-go"
    #     starts without a config file and then never updates any record.
    if ! pgrep -x ddns-go >/dev/null 2>&1; then
        log "ddns-go down; restarting"
        /data/local/linux-env/ddns-go-ctl.sh start >>"$LOG" 2>&1
    fi

    # --- AutoPrimeNet loop (report results + fetch assignments via the v5 API) ---
    if [ -x "$MP/apn/apn_loop.sh" ] && ! pgrep -f "$MP/apn/apn_loop.sh" >/dev/null 2>&1; then
        log "apn_loop down; restarting"
        nohup $MP/apn/apn_loop.sh >/dev/null 2>&1 &
    fi

    # --- mprime ---
    if ! pgrep -x mprime >/dev/null 2>&1; then
        log "mprime down; restarting"
        (cd $FARM && nohup ./mprime -d >> run.log 2>&1 &)
    fi

    # --- rotate run.log if > 50 MB ---
    sz=$(stat -c %s $FARM/run.log 2>/dev/null)
    if [ "${sz:-0}" -gt 52428800 ]; then
        tail -c 2000000 $FARM/run.log > $FARM/run.log.tmp
        mv $FARM/run.log.tmp $FARM/run.log
        log "rotated run.log"
    fi

    sleep 600
done
