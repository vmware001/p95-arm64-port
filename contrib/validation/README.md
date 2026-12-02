# contrib/validation — proving an optimised build still computes correctly

Any change to the gwnum FFT kernels (compiler flags, hand-written assembled
kernels, data-layout changes, ...) must pass **all three layers** below before
it is allowed anywhere near the farm. Speed numbers alone mean nothing: a
broken FFT kernel still produces plausible-looking ECM "no factor" results
while silently wasting weeks of computation.

The current production build (`-O3 -ffp-contract=on -mcpu=cortex_a53`, the
"mc4" binary) passes all three layers.

## Layer 1 — bit-exact arithmetic vs GMP (`gwnum_exact_strict.c`)

gwnum's FFT multiply is **exact by design** (the FFT length is chosen so the
roundoff is far below the carry threshold). Therefore for any inputs a,b the
recovered integer must equal the true value *exactly* - a single differing bit
means the optimisation is broken.

The test performs, for every iteration, four independent checks and compares
each result limb-by-limb against GMP:

| check | operation | expectation |
|---|---|---|
| `mul`    | `gwmul3(a,b)`            | `a*b mod 2^n-1` |
| `add`    | `gwadd3o(a,b)`           | `a+b mod 2^n-1` |
| `sqr`    | `gwmul3(a,a)`            | `a*a mod 2^n-1` |
| `fftmul` | both inputs pre-`gwfft`ed | `a*b mod 2^n-1` |

Inputs cycle through random values, deliberately correlated worst cases
(`a = b = 2^n-2`, `a = b = 1`) and values near the modulus, because that is
where FFT roundoff is largest. The PRNG is seeded deterministically so runs
are reproducible.

Build (host):

```
zig cc -target aarch64-linux-musl -O2 -I<gwnum dir> -I<_deps>/arm64/include \
        -c gwnum_exact_strict.c -o exact_strict.o
zig cc -target aarch64-linux-musl -static -no-pie -s -o exact_strict \
        exact_strict.o libgwnum.a libpolymult.a libgmp.a -lm -lpthread
```

Run (on the box):

```
./exact_strict 1277 400      # small: 64-double FFT
./exact_strict 11213 100     # 512
./exact_strict 264169 15     # production size: 16K FFT (the farm's hot path)
```

Expected: every line ends in `ALL_EXACT`, exit code 0.

To validate a *non-default* FFT implementation (e.g. checking that a table
change selects a different kernel), set `GW_FFT_IMPL=<n>` to force the n-th
implementation of that FFT length.  The harness still requires every recovered
integer to match GMP exactly, so an alternate kernel that is merely different
(different FFT length, radix, or layout) is accepted as long as it is exact:

```
GW_FFT_IMPL=1 ./exact_strict 264169 400    # forced 14K FFT on ARM64
```

## Layer 2 — end-to-end PRP against known historical answers (`mprime_known_results.sh`)

Runs the *complete* client (FFT + carries + Gerbicz check + result reporting)
on small exponents whose answers have been public for decades:

| exponent | expected answer | note |
|---|---|---|
| M1277  | composite `"status":"C"` | smallest Mersenne not fully factored |
| M11213 | prime `"status":"P"` | Mersenne prime, 1963 |
| M19937 | prime `"status":"P"` | Mersenne prime, 1971 |

It creates an isolated scratch dir (`/data/local/tmp/val`), copies the binary
under test, disables PrimeNet, runs the three tests and prints the status
counts. Expected: exactly `1 x C` and `2 x P`, no mprime error/roundoff lines.
The log also shows mprime's own Gerbicz error checks passing.

```
sh mprime_known_results.sh [/path/to/mprime]
```

## Layer 3 — reproduce the existing production results

Two complementary checks:

1. **Digest equality between the old and the new build** on the real workload
   sizes (16K FFT for M264169, 400K for M7831391): run the same number of
   full-size multiplies with a deterministic input and compare a hash over the
   result gwnum's raw FFT doubles / limbs. Any difference means the new build
   is not doing the same arithmetic. (`_work/asm/fftbench_asm.c` from the
   assembly experiment implements this; a digest must be stable across repeated
   runs of the same binary before it can be trusted.)
2. **Re-run a completed ECM curve** from `results.json.txt` with the new build
   and confirm the same outcome is produced (stage 1+2 complete, no factor, no
   FFT-error retries and no "roundoff > 0.40" warnings in run.log).

## ARM64 polymult memory accounting and FFT regression

`polymult_budget.c` checks the NEON byte budget and the thresholds for a 256 KiB
L2 cache. It then checks every coefficient of products using 8192-point and
16384-point polynomial FFTs against an independent integer formula. Build from
this directory with the ARM64 archives and the GMP include/library paths used
by your mprime build:

```sh
cc -O2 -I../../gwnum -I"$GMP_PREFIX/include" polymult_budget.c \
    /path/to/polymult.a /path/to/gwnum.a -L"$GMP_PREFIX/lib" -lgmp -lm -pthread \
    -lc++ -o polymult_budget  # use -lstdc++ with a GCC build on Linux
./polymult_budget
```

Expect `budget=589888`, `two_pass_start=16384`, `max_pass2_size=4096`,
and exact agreement for all 8191 and 16383 coefficients. This test covers the
polynomial FFT threshold, while full work-unit and save/restore tests exercise
mprime's stage-2 selection and checkpointing.

## Practical notes

- Correctness tests are cheap: all of layer 1 takes < 3 s on the box, layer 2
  a few seconds, so run them after *every* rebuild, not just before deployment.
- `giantstruct` is `{int maxsize; int sign; uint32_t *n;}` — the limbs live at
  `g->n`, **not** at an offset of 8 bytes into the struct. Writing to
  `(char*)g + 8` corrupts the `n` pointer and segfaults (this was a real bug in
  the first version of the harness).
- Timing measurements must be taken with the farm paused
  (`kill -STOP $(cat mprime.pid)`, then `kill -CONT` **in all cases**), and
  `taskset` on toybox Android takes a bitmask (`taskset 4` = CPU2), not `-c`.

## Regression fixtures for fixed crashes

`ecm-stage2-replan-regression/` holds the 52 KB ECM stage-2 save file that
used to crash every ARM64 build with SIGSEGV while resuming it (a polymult
stage-2 save re-planned as prime pairing; see that directory's README for the
root cause and reproduction steps).  That crash cost the farm a morning of
crash-looping, so the fixture is kept to make the fix cheap to check on any
future rebuild.

