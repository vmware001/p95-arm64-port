# ECM stage-2 replan SIGSEGV (ARM64) — regression data

This directory holds the save file that triggered a SIGSEGV in mprime on
ARM64 (RK3528 farm, Prime95 v31.07b02 arm64 port) and a short description of
how to reproduce it.

## Symptom

mprime died with `Segmentation fault` while resuming an ECM stage-2 save
file.  The crash was repeatable on every restart, so the whole farm
crash-looped until the save file was removed (77 crashes in one morning).

gdb backtrace (symbols from an unstripped build):

```
#0  get_nominal_size (p=0x7ff7ffcc40 ...) at musl mallocng/meta.h:169
#1  __libc_realloc (p=0x7ff7ffcc40, n=0)  at musl mallocng/realloc.c:17
#2  fill_pairmap (... D=2730, totrels=3456, ...) at ../pair.cpp:1409
#3  ecm (thread_num=3, ...) at ../ecm.cpp:8085
#4  primeContinue (thread_num=3) at ../commonb.c:3393
```

With a UBSan-enabled build the root cause was reported even earlier:

```
thread panic: nan is outside the range of representable values of type 'unsigned long'
../pair.cpp:844 in fill_pairmap
```

## Root cause

1. The save file `e0209939_4` was written by a **polymult** stage-2 plan
   (`stage2_type == ECM_STAGE2_POLYMULT`, `C_done == 445562502`,
   `C == 1801236822`).
2. On resume there was not enough memory for the polymult plan, so
   `ecm_stage2_impl()` re-planned it as **prime pairing**.  The pairing branch
   only reset `last_relocatable` when `state < ECM_STATE_STAGE2`, so the
   polymult save (which never sets `last_relocatable`) kept
   `last_relocatable == 0`.
3. `fill_pairmap()` sanitizes `first_relocatable > last_relocatable` down to
   `first_relocatable = last_relocatable`, i.e. both became 0.
4. `estimate_pairing()` then evaluates `log(0) = -inf`, producing a NaN
   pairing percentage, so the pairmap size estimate
   `est_numprimes * (1.0 - pair_pct / 2) * 1.1` is NaN.
5. `(uint64_t) NaN` yields 0 on AArch64 (`fcvtzu` saturates NaN to zero),
   so the pairmap is allocated with size 0 and the grow loop calls
   `realloc()` on an invalid pointer -> SIGSEGV.  On x86-64 the same
   undefined conversion does not produce this crash, which is why the bug
   is ARM64-specific in practice.

## Fix

Commit `e9dbf3d` ("ecm: fix SIGSEGV when a polymult stage-2 save is
re-planned as prime pairing"):

* `ecm.cpp`: remember the stage-2 type from the save file before selecting a
  new plan, and reset `last_relocatable = B2_start` whenever the previous
  plan was not prime pairing (or stage 2 starts from scratch).
* `pair.cpp`: clamp `B1` to at least 1 in `estimate_pairing()` so a zero
  bound cannot produce a NaN, and clamp the pairmap size estimate to at
  least 1000 bytes so a NaN/negative estimate can never produce a zero sized
  pairmap.

## How to reproduce

Use an ARM64 build of mprime v31.07b02 (the port in this repository).

1. Create an empty run directory and copy a `prime.txt` there with:
   * `NumWorkers=4`, `CoresPerWorker=1`
   * `Memory=1150` (or any value that leaves ~375MB for one high-memory
     worker once the other three stage-1 workers have allocated their
     buffers)
   * `UsePrimenet=0`
2. Add a `worktodo.txt` with at least this line (four copies of the same
   line are ideal, one per worker, all identical to the farm worktodo):

   ```
   ECM=C0912456A557244A236ACBD8F25E3823,1,2,209939,-1,2273758,227375800,1
   ```

3. Copy `e0209939_4` into the run directory and run:

   ```
   ./mprime -d
   ```

   The save file belongs to worker #4 (suffix `_4`).

4. Before the fix (unfixed binary) mprime prints:

   ```
   [Worker #4] Available memory is 376MB.
   [Worker #4] Actual B2 will be 1801238985.  Curve is worth 1.68 B2=100*B1 curves.
   [Worker #4] Estimated stage 2 vs. stage 1 runtime ratio: 0.921
   [Worker #4] Using 375MB of memory.
   Segmentation fault
   ```

   With the fixed binary the same point produces a valid (large) pairing map
   and stage 2 starts, e.g.:

   ```
   [Worker #4] M209939 curve 1 stage 2 at B2=446032860 [0.03%].  Time: 9.666 sec.
   ```

   Note: building the pairing map for this plan (B2 range 445M..1801M,
   D=2730) takes roughly 10 minutes of CPU time in `fill_pairmap` before the
   first `stage 2 at` line appears.  That is expected; it is not a hang.

## Notes

* The file is only 52 KB; keep it around as a cheap regression test for the
  ARM64 ECM stage-2 resume path.
* A viable resume is not necessarily a good use of the farm: this replanned
  pairing stage 2 is estimated at ~16 hours of one core while normal
  polymult stage 2 curves take ~2.5 hours, so the farm intentionally
  discarded this save and let worker #4 restart stage 1 instead.
