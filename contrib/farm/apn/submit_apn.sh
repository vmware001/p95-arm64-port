#!/system/bin/sh
# Submit new mprime results to PrimeNet through AutoPrimeNet (v5 API, report-only).
# Runs on the box itself: the arm64 Debian chroot (/data/local/debian64) provides
# Python 3.11 + requests; /data/adb/mprime is bind-mounted into the chroot.
# Idempotent: AutoPrimeNet keeps results_sent.txt and PrimeNet answers error 47
# ("Work no longer needed") for duplicates, which AutoPrimeNet treats as final.
MP=/data/adb/mprime
APN=$MP/apn
D=/data/local/debian64
LOG=$APN/submit.log
log() { echo "$(date '+%F %T') $*" >> "$LOG"; }

# 1) make sure the chroot and the farm bind mount exist (debian64.sh sets up proc/sys/dev)
/data/local/linux-env/debian64.sh /bin/true 2>/dev/null
if ! mount | grep -q "$D/data/adb/mprime "; then
    mkdir -p "$D/data/adb/mprime"
    mount -o bind /data/adb/mprime "$D/data/adb/mprime" 2>/dev/null || \
        /bin/busybox mount -o bind /data/adb/mprime "$D/data/adb/mprime" 2>/dev/null
fi
if ! mount | grep -q "$D/data/adb/mprime "; then
    log "ERROR: /data/adb/mprime bind mount into $D failed"
    exit 3
fi

# Stage a complete-line range from mprime's append-only file. The helper first
# resumes any durable pending batch, if one exists, without touching mprime's file.
/data/local/linux-env/debian64.sh /usr/bin/python3 "$APN/result_spool.py" >> "$LOG" 2>&1 || exit $?
[ -s "$APN/results.json.txt" ] || { log "no new results"; exit 0; }

# 2) submit the private durable snapshot through AutoPrimeNet.
#    Upstream AutoPrimeNet (dev, commit aca2b99 / PR #49) selects the
#    Prime95/MPrime program profile with --prime95 and sends the untrusted
#    (dummy) security parameters, so report-only submission needs no local patch.
#    The "d=" flag of an ECM result is decided from the worktodo lines in
#    AutoPrimeNet's own workdir (upstream PR #51): while other curves of the same
#    assignment are queued the result goes out with d=0, and only the last curve
#    (or a found factor) closes the 50-curve assignment.  This program only
#    reports results, so hand AutoPrimeNet a fresh copy of mprime's queue with
#    the "[Worker #N]" section headers stripped (it logs those as bad lines).
grep -v '^\[Worker #' "$MP/farm1/worktodo.txt" > "$APN/worktodo.txt" 2>/dev/null
/data/local/linux-env/debian64.sh /usr/bin/python3 "$APN/autoprimenet.py" \
    -w "$APN" -u vm001 --prime95 -r results.json.txt --report-results >> "$LOG" 2>&1
rc=$?
# Reconcile the cumulative APN ledger with this pending batch. The journal and
# source cursor advance only after every pending line is confirmed handled.
/data/local/linux-env/debian64.sh /usr/bin/python3 "$APN/result_spool.py" >> "$LOG" 2>&1
spool_rc=$?
log "spool reconcile rc=$spool_rc"
[ "$spool_rc" -eq 0 ] || exit "$spool_rc"
if [ "$rc" -ne 0 ]; then
    log "AutoPrimeNet failed rc=$rc - unhandled results left in place"
    exit "$rc"
fi
exit 0
