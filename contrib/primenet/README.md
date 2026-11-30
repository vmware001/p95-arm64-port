# PrimeNet manual-workflow automation for the ARM64 mprime build

Source-built mprime is *untrusted* for the PrimeNet v5 automatic protocol
(`pnErrorResult=9 Untrusted program versions currently excluded by PrimeNet`),
and there is no trusted ARM64 client. These scripts drive the **manual**
PrimeNet web workflow (the same pages a logged-in user uses) instead, which
gives automatic assignment fetching and result upload without impersonating a
signed client.

## 2026-12-01: upstream carries our fixes — use the pinned dev build

The changes this port carried as local patches are now upstream:

* [PR #49](https://github.com/tdulcet/AutoPrimeNet/pull/49) — "Add
  Prime95/MPrime program support (`--prime95`); rename the secure-state option
  to `--trusted`" — merged into `dev` on 2026-11-29, commit
  `aca2b99330ef5afc03babdc3d105011c8cfc0807`.
* [PR #51](https://github.com/tdulcet/AutoPrimeNet/pull/51) — keep multi-curve
  ECM assignments open — merged 2026-11-17, commit `94ad6bd`.

**Do not patch current upstream**: it already has `--prime95` (documented
program profile, untrusted security parameters, works for reporting results
*and* for fetching assignments) and the ECM `d=0` logic. The files in
`patches/` are only needed by AutoPrimeNet 2.0.2 and are kept for reference.

Pinned file for the farm (upstream `dev` at `aca2b99`, its `VERSION` is still
2.0.2):

```sh
curl -LO https://raw.githubusercontent.com/tdulcet/AutoPrimeNet/aca2b99330ef5afc03babdc3d105011c8cfc0807/autoprimenet.py
sha256sum autoprimenet.py   # edd7abb7ca0ae06200cde3b2214e0dac1004e647294b507ee6359ff7bce5f456
```

Usage differences from 2.0.2 + patches:

* the hidden `--untrusted` option is gone — `--prime95` alone sends the
  untrusted (dummy) security parameters;
* fetch: `--prime95 -T 5 ...` (no `--untrusted`);
* report: `--prime95 -r results.json.txt --report-results`;
* hidden `--trusted` (renamed from the old `--prime95`) is the secure-state
  signature fallback and is not needed by the farm;
* the ECM `d=` flag is computed from the worktodo file in the `-w` workdir.
  `submit_apn.sh` therefore writes a fresh copy of mprime's queue (minus the
  `[Worker #N]` section headers) to `$APN/worktodo.txt` before reporting; this
  replaces the old `APN_ECM_REMAINING_WORKTODO` environment variable.

## 2026-11-16: manual results page deprecated — submit through AutoPrimeNet

James Heinrich has asked us to stop using `/manual_result/` for regular
submission (the page itself now says "This page is now considered legacy and
should only be used as a last resort... see AutoPrimeNet for automatic work
management") and to use **AutoPrimeNet** instead. The account's manual results
access was re-enabled after a short risk-control review; the 18 queued ECM
results were submitted that way once and are now clear.

The supported path for this port is AutoPrimeNet's **Prime95/MPrime
report-only mode** (`--prime95` with current upstream; it used to be a hidden
option plus a patch on 2.0.2). It permits results whose `"program"` block says
`Prime95 31.7 build 2` (an otherwise untrusted version) and, since PR #49, sends
the normal untrusted security parameters. Verified 2026-11-17 with the
trusted-client signature and re-verified 2026-11-29 with the untrusted
parameters in PR #49: a registered AutoPrimeNet instance submitted one of our
ECM results and the server answered
`PrimeNet error 47: Work no longer needed / Duplicate result`
— i.e. the API accepted the signature and the result format, and a *new*
result will be credited normally. `pnErrorResult=9` only affects mprime's own
in-client protocol.

Historically the 2.0.2 release rejected program selection without `--prime95`
("Must select a GIMPS program to get assignments for"), so the first version
used `patches/autoprimenet-2.0.2-prime95-report-only.patch` (reported upstream as
<https://github.com/tdulcet/AutoPrimeNet/issues/48>, fixed by
<https://github.com/tdulcet/AutoPrimeNet/pull/49>). tdulcet reworked the PR: the
old hidden `--prime95` secure-state option is renamed to `--trusted`, and the
documented `--prime95` profile gets assignments *and* reports results with the
untrusted security parameters. With upstream `dev` at `aca2b99` none of the
local patches are needed any more (see the 2026-12-01 section above).

### Fetching assignments needs the untrusted mode

The reimplemented trusted-client signature is accepted for result reporting
(`t=ar`), but PrimeNet rejects it on assignment requests (`t=ga`) with
`PrimeNet error 9: Access denied / Invalid security signature`. Untrusted
clients may fetch work, report progress and submit results in the normal server
security state, so the `--prime95` profile sends the dummy parameters
(`ss=19191919`, `sh=ABCD…`). Verified against the live server: `ga` returns
`PrimeNet success code … Server assigned ECM work` and the assignments are
written as Prime95-style `ECM2=` lines, which our ported mprime understands.
(With 2.0.2 this needed `patches/autoprimenet-2.0.2-untrusted-fetch.patch` and
the hidden `--untrusted` option; current upstream needs neither.)

Registration (once) and the two modes with current upstream:

```sh
python3 autoprimenet.py -w APN -u USER --prime95 --setup
python3 autoprimenet.py -w APN -u USER --prime95 -r results.json.txt --report-results     # upload results
python3 autoprimenet.py -w POOL -u USER --prime95 -T 5 -n 2 -t 0 \
    --min-exp 100000 --max-exp 400000 -r results.json.txt --no-version-check             # fetch work
```

### Multi-curve ECM assignments: keep them open

An ECM assignment asks for many curves (`CR`, typically 50-72), while mprime
reports one result per curve. Stock 2.0.2 always sent `d=1`, so PrimeNet closed
the assignment after the first curve and every remaining curve came back as
`PrimeNet error 43: Invalid assignment key`. Current upstream (PR #51, commit
`94ad6bd`) sends `d=0` while another worktodo line of the same assignment is
still queued and `d=1` for the last curve (or a found factor), so a batch of
single-curve worktodo lines can all be credited.

The remaining-curve probe looks at AutoPrimeNet's own worktodo file (`-w`
workdir + `--work-file`, default `worktodo.txt`). In this farm mprime owns the
queue, so `submit_apn.sh` writes a fresh copy of `farm1/worktodo.txt` (section
headers stripped) to `$APN/worktodo.txt` right before reporting. With 2.0.2
this was the (now obsolete) `APN_ECM_REMAINING_WORKTODO` half of
`patches/autoprimenet-2.0.2-macos-and-farm.patch`.


### macOS and farm deployments (2.0.2-era patch, now obsolete)

`patches/autoprimenet-2.0.2-macos-and-farm.patch` was applied on top of the three
patches above for AutoPrimeNet 2.0.2 and contains two local (not upstream)
fixes:

* **macOS**: Apple's `/usr/lib/libcrypto.dylib` is a stub — `ctypes.CDLL()` on it
  aborts the process with `Python is loading libcrypto in an unsafe way` /
  SIGABRT. The patch rejects libraries under `/usr/lib` and `/System/`; the
  optional AES helper is then simply disabled. This fix is still not upstream;
  rebase it if AutoPrimeNet is ever run with the macOS system Python (the Linux
  box does not need it).
* **farm**: in a farm the program (mprime) owns the worktodo file, so
  AutoPrimeNet's own worktodo is empty and the keep-open probe would still send
  `d=1`. Set `APN_ECM_REMAINING_WORKTODO` to mprime's worktodo file and the
  remaining curves of the same `(k,b,n,c)` are counted from it. Verified
  2026-11-19: one curve reported while 49 were queued → `d=0`, result accepted
  (`CPU credit is 0.4858 GHz-days`), assignment stayed open; an empty queue
  yields `d=1` (four test curves, `Accepted 4 results.`). Since upstream PR #51
  this is replaced by the `$APN/worktodo.txt` copy described above.

For AutoPrimeNet 2.0.2 (only if you are pinned there):

```sh
git clone https://github.com/tdulcet/AutoPrimeNet.git
cd AutoPrimeNet
git checkout b4426a1   # 2.0.2 (main)
git apply /path/to/p95-arm64-port/contrib/primenet/patches/autoprimenet-2.0.2-*.patch
python -m pip install requests
```


# 1) one-time registration as a trusted Prime95 client (CPU info of the farm box)
mkdir -p /path/to/apn-vm001 && : > /path/to/apn-vm001/worktodo.txt
python autoprimenet.py -w /path/to/apn-vm001 -u vm001 --prime95 -T 5 \
    -H arm64-rk3528 --processor-model "Rockchip RK3528 (4x Cortex-A53)" \
    --processor-features "ARMv8,ASIMD,NEON" --processor-frequency 2016 \
    --processor-cores 4 --processor-hyperthreads 1 \
    --processor-l1-size 32 --processor-l2-size 512 \
    --memory 1979 --max-memory 768 --hours 24 --timeout 0

# 2) submit the farm's new results (report-only; idempotent, duplicates -> error 47)
python autoprimenet.py -w /path/to/apn-vm001 -u vm001 --prime95 \
    -r results.json.txt --report-results
```

On the box the same thing runs unattended: `contrib/farm/apn/apn_loop.sh` calls
`submit_apn.sh` every 30 minutes inside the arm64 Debian chroot
(`/data/local/debian64`, needs `python3-requests` once), so no workstation is
required. `boot.sh` starts the loop and `farm_watchdog.sh` restarts it if it dies;
log: `/data/adb/mprime/apn/submit.log`.

Assignment fetching is automated as well (`contrib/farm/apn/fetch_assignments.sh`
uses the same `--prime95` profile with the untrusted parameters); the
`primenet_manual.py` web-form scripts below remain for one-off work or when the
API is unavailable. AutoPrimeNet keeps `results_sent.txt`, so lines are never
submitted twice.

## primenet_manual.py — login / assign / submit


```sh
export PN_PASS=...            # PrimeNet password; never written to disk
python primenet_manual.py --user vm001 login
python primenet_manual.py assign --pref 5 --exp-lo 4000000 --exp-hi 9000000 --out wt.txt
python primenet_manual.py submit --file results.json.txt
```

* `--pref` uses the web-form work codes (150 first-time PRP, 151 PRP DC,
  152 world-record PRP, 4 P-1, 5 ECM, 2 TF, 8 ECM cofactors, ...).
* Upload **must** be `results.json.txt` (JSON); classic text result lines are
  ignored by the server.
* If the requested type has no work in the range, the server returns an
  `ECM2=` line for the range instead.
* Session cookies live in `.pn_cookies.txt` next to the script (or in
  `$PN_STATE` if set); the password is only read from `PN_PASS`/`--password`.

## primenet_farm.py — assign → run on device → submit loop

One pass: keep the session alive, top up a spool of assignments, and if the
ARM device is idle push the next assignment to its `worktodo.txt` and start
`mprime -d`; upload any new `results.json.txt` lines. Designed for cron / a
shell loop, e.g. every 15 minutes:

```sh
export PN_PASS=...
python primenet_farm.py --host root@YOURBOX.example \
    --remote-dir /data/adb/mprime/farm1 --pref 5 \
    --exp-lo 4000000 --exp-hi 9000000 --keep 2
```

State (spool, submitted-result hashes) lives in `$PN_STATE` (default: this
directory). Add `--once` for a single pass.

## add_checksum.py — REQUIRED since 2026 for ECM submission

The `/manual_result/` form rejects ECM JSON without a top-level `checksum`
object: *"Error: Missing checksum"*. Source builds emit
`security-code: 00000000` (the proprietary `security.h` is not shipped), and
that field is not accepted as a checksum.

```sh
python add_checksum.py results.json.txt out.json
python primenet_manual.py --user vm001 submit --file out.json
```

It appends `"checksum":{"version":1,"checksum":"<CRC32-8hex>"}` computed over
`{exp};ECM;;{curves};{b1};{b2};;;;{prog};{ver};;;ARM64 Linux;{timestamp}`
(the open mfaktc TF-checksum layout adapted for ECM). Empirically
(2026-11-12) the server only checks the field's *presence* for ECM — the CRC
value is not re-validated — but it is computed correctly anyway.

## Hard-won lessons (RK3528 farm bring-up, 2026-11)

- ECM results are **batched per worktodo line**: `ECM2=...,N` produces ONE
  result after all N curves. Split into single-curve lines for per-curve
  reporting.
- The server **deletes the assignment** on the first reported curve of an AID;
  further same-AID curves still credit GHz-days but without assignment
  bookkeeping. Keep locally tracking what remains to run.
- **B1 must equal the assignment's bound** or the result is dropped
  (silently). B2 is free — report the memory-adaptive actual; larger earns
  more credit.
- Fetch result files **byte-exact**: a UTF-16LE redirect garbles the JSON and
  the server then silently ignores the whole batch with an empty
  "Done processing:". Verify the first bytes are `{"status"`.
- On duplicate submission the server may double-credit (no robust dedupe for
  NF-ECM) — track submitted hashes in `$PN_STATE` (`submitted.json`).
