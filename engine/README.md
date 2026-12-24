# veririsk engine (Track A)

A C++20 engine for the `veririsk-mrm` contract: pricing, Greeks, historical VaR and ES by full revaluation, P&L explain, and a credit migration and default simulation for economic capital and the IRC. It depends on nothing but the standard library.

```sh
TOOLCHECK_SCOPE=engine make engine        # from the repository root: build, tests, frozen vectors
cmake -S engine -B engine/build && cmake --build engine/build -j && ctest --test-dir engine/build -j4
engine/build/veririsk --help
engine/build/bench/veririsk_microbench --data data/v1 --out out/bench
```

`TOOLCHECK_SCOPE=engine` skips the check for uv and LaTeX, which the engine does not need.

## What was checked

The engine was written from `SPEC.md` alone. The throwaway model behind the reference results was not opened, so agreement is evidence about both sides. Track B's own comparison code reaches the same verdict on the same files. This closes most of the gap that section 11 of the specification lists as "not checked".

| Reference file | Numbers compared, all within tolerance | Largest difference (USD where the file is in USD) |
| --- | --- | --- |
| positions.csv | 1,056 | below 0.0000001 |
| buckets.csv | 622 | below 0.0000001 |
| ladder.csv | 924 | 0.0000003 |
| market_risk.csv | 32 | 0.0000002 |
| scenarios.csv | 10,000 | 0.0000003 |
| backtest.csv | 8,000 | 0.0000003 |
| explain.csv | 2,750 | 0.000001 |
| stress_positions.csv | 264 | below 0.0000001 |
| credit.csv | 90 | 0.000001 |
| convergence.csv | 3,840 | 0.0000004 |
| credit_contrib.csv | 56 | 0.0000006 |
| credit_hist.csv | 260 | none |
| pilot.csv | 14 | below 0.0000001 |
| benchmark.csv | 18 | 0.000004 |
| class_corr_stress.csv | not the engine's: Track B writes it | |

- **Bonds and CDS:** all 48 agree to 3e-16 per unit of notional, which is rounding. They also agree with numerical integration of the defining integrals to 1e-12, in today's market and in 19 invented extreme ones.
- **Two implementations of everything hot:** the vector kernel is tested against scalar code written straight from the formulas, on every position in some 230 markets and path by path in the credit model.
- **Same bytes everywhere:** g++ 13 and clang 18, three instruction sets, and 1 to 8 threads all write identical files. That needs one maths library; another libm may change last digits, within the tolerances.
- **Clean builds:** `-O3 -Wall -Wextra -Wshadow -Wconversion -Wpedantic -Werror` on both compilers. The tests also pass under the address and undefined-behaviour sanitizers, all but the convergence comparison, which is too slow there. The multi-threaded ones pass under the thread sanitizer.

## Variance reduction

The question is how much error is left for the same number of paths, and for the same computing time. Each figure below comes from 1,024 independent runs of 32,768 paths. "Error" is the real spread of the 99.9% loss across those runs, not what a single run says about itself.

| | Method | Error of the 99.9% loss, USD | Times smaller | Variance, equal paths (95% range) | Variance, equal time | Variance of the ES, equal paths | Variance of the mean loss, equal paths |
| --- | --- | --- | --- | --- | --- | --- | --- |
| EC | Plain | 2,230,064 | 1.0× | 1.00× | 1.00× | 1.00× | 1.00× |
| EC | Antithetic | 2,171,944 | 1.0× | 1.05× (0.93 to 1.19) | 1.05× | 1.08× | 1.69× |
| EC | Importance sampling | 220,518 | 10.1× | 102× (90 to 116) | 18× | 339× | 0.33× |
| EC | Both | 222,976 | 10.0× | 100× (88 to 113) | 17× | 332× | 0.52× |
| IRC | Plain | 875,453 | 1.0× | 1.00× | 1.00× | 1.00× | 1.00× |
| IRC | Antithetic | 860,833 | 1.0× | 1.03× (0.91 to 1.17) | 1.02× | 1.01× | 1.49× |
| IRC | Importance sampling | 121,464 | 7.2× | 52× (46 to 59) | 11× | 142× | 0.25× |
| IRC | Both | 120,836 | 7.2× | 52× (46 to 59) | 12× | 136× | 0.35× |

"4×" means that the variance is a quarter of the plain one. Values below 1 mean worse than plain.

**Why importance sampling works here.** A 99.9% loss needs one or two large names to default. A plain run sees such a path once in a thousand. The tilt solves, for every path, for the change of default probabilities that puts that path's expected loss exactly at the target, then corrects with a weight. About half of all paths then land in the tail.

**Why antithetic variates do not, and could not.** They pair each path with its mirror image, and gain when the two halves have opposite errors. The error of a quantile is the error in counting how often the loss exceeds it. For an event of probability p, the correlation between the two halves cannot be below −p/(1 − p), because they cannot both occur less often than never. So the variance can fall by at most the fraction p/(1 − p), which is 0.1% at a 99.9% level. The measured correlation is −0.0010, the bound itself. The rule to carry over: antithetic variates suit averages of monotone functions, and are useless for rare events.

They do help the mean loss, as the last column shows. After importance sampling they add nothing measurable either, probably because the tilt has already re-centred each path on the target (measured correlation +0.08 for EC, +0.04 for IRC).

**What importance sampling costs.** It makes the simulated mean loss noisier, because it spends its paths in the tail. That is why expected loss comes from the closed form and not from the simulation.

The contract fixes the random draws, so the antithetic runs live in their own command, `veririsk variance`, on their own streams (8 and 9). They touch no contract file.

## Speed

Measured on 4 cores of an Intel Xeon at 2.30 GHz (AVX-512), g++ 13.3, a shared virtual machine whose speed varied by up to 40% between runs. Latencies are for one thread. Full tables are in `results/`.

| Operation | p50 | p95 | p99 | Per second |
| --- | --- | --- | --- | --- |
| One bond, scalar | 1.5 µs | 1.8 µs | 2.1 µs | 618k valuations |
| One CDS, scalar | 4.9 µs | 5.6 µs | 6.8 µs | 201k valuations |
| One swap, scalar | 260 ns | 320 ns | 378 ns | 3.8m valuations |
| One option, scalar | 67 ns | 103 ns | 109 ns | 12.6m valuations |
| Book of 66 positions, 1 market, scalar | 108.1 µs | 143.6 µs | 162.2 µs | 612k valuations |
| Book of 66 positions, 8 markets, vector | 26.7 µs | 32.8 µs | 63.9 µs | 20.0m valuations |
| VaR and ES: 500 revaluations of the trading book | 1.24 ms | 1.64 ms | 1.75 ms | 19.0m valuations |
| All 129 sensitivities of all 66 positions | 307.6 µs | 451.6 µs | 501.1 µs | 25.3m sensitivities |
| EC, 64 plain paths | 28.3 µs | 46.1 µs | 71.9 µs | 1.9m paths |
| EC, 64 importance-sampled paths | 196.9 µs | 245.8 µs | 267.8 µs | 330k paths |
| IRC, 64 plain paths | 107.5 µs | 152.7 µs | 170.9 µs | 591k paths |
| IRC, 64 importance-sampled paths | 492.3 µs | 613.8 µs | 698.9 µs | 132k paths |

| Whole workload | 1 thread | 4 threads | Speed-up |
| --- | --- | --- | --- |
| Backtest: 1,000 days × 500 revaluations | 1.24 s | 0.42 s | 3.0× |
| EC, 524,288 plain paths | 0.23 s | 0.07 s | 3.3× |
| EC, 131,072 importance-sampled paths | 0.34 s | 0.11 s | 3.0× |

The eight engine commands take about 13 seconds together on 4 threads, of which `credit` is 2.7. Against scalar code written straight from the formulas, the flat-array book is 33 times faster per valuation and the credit kernel 32 to 34 times per path. That scalar code was written for clarity, so part of the gain comes from no longer repeating work, not from vectors: AVX-512 alone is worth 2.0 times over the baseline instruction set.

What made the difference, with the reason for each:

1. **One shape for every market.** A market is a row of 129 doubles in the order of `history.csv`, and the history is stored factor by factor. Eight consecutive scenarios are eight neighbouring numbers, so they load as one vector and are priced together. Nothing is converted or transposed.
2. **Schedules resolved once.** Dates, curve intervals and interpolation weights never change with the market. The constructor turns each cash flow into two indices and two weights in a flat array. A revaluation is then a pass over that array, with no allocation.
3. **One exponential per cash flow.** The logs of the discount factor and the survival probability are both linear in the inputs, so they are added before the exponential, not multiplied after it.
4. **No third exponential in the default integrals.** Over a segment, `D M0(x) = sqrt(Da Db) sinh(x/2)/(x/2)`. The two end values are already known, the series has only positive terms, and it needs half as many of them.
5. **Thresholds in the right space.** Plain sampling compares `ε` with a threshold and needs one inverse normal per issuer. Comparing `u` with `Φ(threshold)` is the same event and needs up to seven distribution functions.
6. **Work only where it matters.** Recovery is turned into a normal and priced only for issuers that default. Volatility and spot scenarios revalue only options.
7. **A better root finder for the tilt.** Halley's method on the logarithm of the tilted mean, started from a small table, needs 3.5 evaluations per path instead of the 5.1 of Newton (EC). In the IRC the exponentials are shared by the four quarters.
8. **Replay instead of storage.** The generator is a function of the path number, so contributions by issuer recompute the tail paths instead of storing 31 losses for every path.
9. **Sort only the tail.** The 99.9% quantile of 524,288 losses needs the top thousand in order, not all of them.

The kernel source is compiled three times (baseline, AVX2, AVX-512) and the best version is chosen at start-up, so the binary is portable and needs no `-march`. `VERIRISK_ISA=baseline` forces one.

## Choices that differ from the letter of the brief

| Topic | What the engine does | Why |
| --- | --- | --- |
| `third_party/json.hpp`, `doctest.h` | A strict JSON reader (`json.cpp`) and a 100-line test harness instead | The brief asks for no dependency beyond the standard library, and nothing has to be downloaded or kept up to date |
| OpenMP | `std::thread`, with `OMP_NUM_THREADS` still respected | OpenMP adds libgomp at run time, and the thread sanitizer cannot see inside it, so the race test would prove nothing |
| "Bisect at least every third step" (section 5) | Bisects whenever a step fails to halve the residual | The same guarantee against endless bouncing, without spending steps on paths that already converge. The root is unique, so the result is the same |
| Hazard past the last tenor | If a knot was raised to the running maximum, the raised value is held flat | Section 3 does not say. The other reading could make a survival probability rise. No reference number depends on it |

**One gap in the specification.** Section 5 says that issuer i draws at dimensions 6 + 2i and 7 + 2i. The one-factor benchmark of section 7 reproduces only if its single factor takes dimension 0 and issuer i draws at 1 + 2i and 2 + 2i. The general rule is K + 2i and K + 1 + 2i for K factors. A sentence in the next version of the specification would settle it.

## Layout

| Path | Contents |
| --- | --- |
| `include/veririsk/types.hpp` | Factor order, inputs, units |
| `src/contract.cpp`, `json.cpp`, `csv.cpp`, `dates.cpp` | The border: loading, the eight semantic rules, output format |
| `src/curves.cpp`, `moments.cpp`, `pricers.cpp`, `greeks.cpp` | Scalar pricing, to be read next to sections 3 and 6 |
| `src/batch.cpp`, `kernel_body.inc`, `lanes.inc` | Flat-array valuation and the vector kernels |
| `src/scenario.cpp`, `quantile.cpp` | VaR, ES, backtest, explain, ladders, stress |
| `src/credit.cpp`, `importance.cpp`, `study.cpp` | Credit model, pilot and contributions, variance study |
| `src/commands.cpp`, `cli.cpp`, `selftest.cpp` | The commands of section 1 |
| `tests/`, `bench/`, `tools/`, `results/` | Tests, microbenchmark, toolcheck, measured CSV files |

Exit codes follow the contract: 0 success, 1 a check failed, 2 malformed input, 3 internal error.
