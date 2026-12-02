# FFT-length selection on Cortex-A53: 14K beats the default 16K by 6.6%

**Verdict: real, repeatable gain — adopted for the RK3528 farm (Cortex-A53
only).** Range: exponents 256,001 … 297,700 (the 14K coverage window).

This directory records the measurement, the correctness gates, and the negative
results found along the way, so the same ground is not re-covered.

## Why this was worth trying

gwnum picks an FFT implementation from the x86-oriented `multtable2.h` table by
"best implementation for" (BIF) class.  On ARM64 the CPU maps to
`BIF_CORE2`, and the 14K entry (`xfft_hg_14K_ip_8_4_*`, `multtable2.h:117-121`)
only carries CORE/P4 BIF variants — so 14K was never selectable and every
256K–297K exponent silently used the bigger, slower 16K FFT.

That is a *selection* gap, not a kernel gap: the 14K kernels were already
compiled into the shipped binary.

## Measurement (RK3528, 4× Cortex-A53 @2016 MHz, farm SIGSTOPped, `taskset 4`)

`_work/asm/fftbench_asm.c` with `GW_FFT_IMPL` (nth-implementation selector),
full-size pseudo-random operand, 1500 multiplies per run, 7 interleaved rounds:

| selection | FFT | median ms/multiply | throughput vs auto |
|---|---|---|---|
| auto (before patch) | 16K, Pass1=64 | 1.0587 | — |
| `GW_FFT_IMPL=1` | 14K CORE, Pass1=56 | 0.9928 | **+6.64%** |
| `GW_FFT_IMPL=2` | 14K P4, Pass1=56 | 0.9917 | **+6.76%** |

The two 14K entries are within noise of each other; the CORE entry is used
because its BIF class is what the patch maps to.

## Correctness gates (all passed)

1. **GMP bit-exact** (`contrib/validation/gwnum_exact_strict.c`, new
   `GW_FFT_IMPL` support): 400 iterations × 4 checks = **1600 exact checks**,
   `fails=0`, at each of 264169, 291143 (near the boundary) and 297700 (top of
   14K coverage).  Each run confirms `fftlen=14336`.
   Two further per-implementation runs (300 iterations, 1200 checks each, also
   `fails=0`): the **P4 14K kernel** (`GW_FFT_IMPL=2` at 264169, the one a
   benchmark database could select instead of CORE) and the **farm's current
   exponent** M267643 on the CORE kernel (`GW_FFT_IMPL=1`).
2. **End-to-end known answers** (`contrib/validation/mprime_known_results.sh`
   with the rebuilt client): `M1277` composite, `M11213`/`M19937` probable
   prime, Gerbicz checks passed, no roundoff/error lines.
3. **Full-client FFT selection**: mprime's own log reports
   `Using type-0 FFT length 14K, Pass1=56, Pass2=256, clm=4` for M264169.
4. **Boundary behaviour**: auto-select 14K at M291143, 16K at M300000.

Known limits of this change: the zero-padded path (`k > 1`, tiny `n` or
`|c| > 1`) is not exercised, because the farm only runs `k=1, b=2, c=-1`, where
gwnum never generates a zero-padded candidate.  Negacyclic DWT (`c > 0`) has
no 14336 entry in its own table, so the patch cannot affect it, and the
ECM/P-1 stage-2 Montgomery path requires cyclic and negacyclic FFTs of the same
length, so it stays on 16K.

## The patch

`gwnum/gwnum.c:calculate_bif()`, guarded to the measured core only:

```c
#if defined(__aarch64__)
	if (fftlen == 14336 && CPU_MODEL == 0xD03) retval = BIF_I7;
#endif
```

`CPU_MODEL` is the MIDR part number (`cpuid.c`), `0xD03` = Cortex-A53.  x86
builds and other ARM64 cores are untouched; other CPUs keep the old choice.

## Negative results from the same session (do not repeat)

* **polymult FMA variant** (upstream `VFMA=1` path enabled for the 128-bit
  ARM64 polymult): 24 runs, every coefficient exact, but throughput **−0.38%
  (8K poly-FFT) / −0.34% (16K poly-FFT)**.  Not adopted; the code was reverted.
* **10K FFT (current farm work)**: only two implementations exist (CORE + P4)
  and auto already picks CORE; no gain available there.
* The main FFT kernels were re-confirmed as already at the A53's delivered rate
  (see `../pass2/` and `../asm-pass1/`).

## Reproduce

```sh
# build the harness (see ../../validation/README.md for archives)
GW_FFT_IMPL=1 taskset 4 ./bench_impl 264169 1500     # forced 14K
GW_FFT_IMPL=0 taskset 4 ./bench_impl 264169 1500     # auto
```

Farm safety protocol used throughout: `kill -STOP` the farm before measuring,
`kill -CONT` afterwards, hard watchdog that always resumes it.
