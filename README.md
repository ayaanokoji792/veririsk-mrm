# veririsk-mrm

A market and credit risk engine for a synthetic trading and banking book, together with the model validation that a bank would put around it. The engine is C++20, calibration and validation are Python, and the results appear in a browser dashboard and a three-page [validation memo](docs/mrm_report.pdf) written under SR 26-2, the 2026 guidance that replaced SR 11-7.

**[Open the live dashboard](https://ayaanokoji792.github.io/veririsk-mrm/dashboard/)**

All data is synthetic. Nothing here is a regulatory capital calculation.

## Engineering & Risk Highlights

<!-- BEGIN GENERATED TABLE (docs/make_numbers.py) -->
| | Result | Where it comes from |
| --- | --- | --- |
| **Engineering** |  |  |
| Economic capital simulation | 7.5m plain or 1.2m importance-sampled paths per second | engine/results/throughput.csv |
| VaR and ES, 500 full revaluations of the trading book | 1.2 ms on one thread | engine/results/latency.csv, median |
| Backtest, 1,000 days of 500 revaluations | 0.42 s, 61.4m valuations per second | engine/results/throughput.csv |
| Thread scaling | 3.0x on 4 threads, same output bytes | engine/results/throughput.csv |
| Variance cut by importance sampling, 99.9% loss | 102x for EC and 52x for IRC at equal paths; 18x and 11x at equal computing time | engine/results/variance_reduction.csv, 1,024 runs |
| Full credit run, 10 simulations | 2.7 s, 4 threads, Intel Xeon at 2.10 GHz | `veririsk credit`, wall time |
| `make reproduce` from a clean copy | 68 s with the locked Python packages, 4 threads, Intel Xeon at 2.10 GHz | `time make reproduce` |
| Agreement of three separate programs | engine within tolerance on all its files; challenger on 52,158 values in 15 files | `mrm compare`, docs/figures/data/replication.json |
| Closed-form bond and CDS prices | largest error 3.7e-16 against quadrature | PRC-01, per unit notional |
| Validation suite | 47 tests, 0 integrity failures, 4 findings | validation.json |
| **Risk** |  |  |
| 10-day VaR, 99%, trading book | $9.49m (95% interval 6.8 to 14.2) | market_risk.csv |
| The same by 1-day x sqrt(10) | $8.75m, 7.9% lower; for ES 4.0% higher | market_risk.csv |
| Economic capital, 99.9%, one year | $66.6m, or $78m to $107m under a Student-t copula with 10 to 3 degrees of freedom | credit.csv, copula_uplift.csv |
| Incremental risk charge | $30.6m simulated, $30.5m by the exact method; $42.7m with a Student-t copula | credit.csv, fourier_vs_simulation.csv |
| Share of the capital tail in two names | 73%, or 40% with a Student-t copula | credit_contrib.csv, supplement |
| 99% VaR backtest, 1,000 days | 11 exceptions, 10 expected, but clustered (p = 0.0003) | BTM-01, BTM-02 |
| Basel traffic light, 250 days | Yellow, 6 exceptions | BTM-05 |

Risk numbers: C++ engine run. Engine speeds: Intel(R) Xeon(R) Processor @ 2.30GHz, 4 threads, a shared virtual machine whose speed varied by up to 40%.
<!-- END GENERATED TABLE -->

`make report` rewrites this table from the results and compiles the memo to `out/report/mrm_report.pdf`. Copy that file over `docs/mrm_report.pdf` if the results change. Only the two wall times are typed by hand, in `docs/benchmarks.json`.

Two results appear elsewhere in the repository with a different value, because they are measured differently:

- **Economic capital** is $66.6m in the table, the memo and the dashboard, which use the simulation. The charts in `docs/figures` use the exact Fourier method and show $66.4m.
- **The variance cut** is 102x and 52x in the table, from 1,024 runs of 32,768 paths each. The specification and the convergence chart show 75x and 46x, the validation test's average over four path counts with 48 runs each.

## Run it

| Command | What it does | Needs |
| --- | --- | --- |
| `make reproduce` | Builds and tests the engine, runs everything, compares with the reference results, validates, then refreshes the dashboard and compiles the memo | g++ 13+, CMake 3.28+, uv, latexmk, GNU make 4.3+ |
| `make preview` | Dashboard and memo from the reference results, without building the engine | python3, latexmk |
| `make serve` | Serves the dashboard at `localhost:8000/dashboard/` | python3 |

You can also double-click `dashboard/index.html`. It has no build step and makes no outside request.

## How the three tracks meet

```text
data/v1 --> engine/  --out/run/*.csv-->  mrm/  --out/validation.json--+--> dashboard/data/ --> dashboard/index.html
                                                                      +--> docs/mrm_report.tex --> out/report/mrm_report.pdf
```

The tracks share files and never code. The files, formulas and tie-breaking rules are fixed in [`SPEC.md`](SPEC.md), and `docs/contract/golden` holds the reference results that each track is tested against. `make reproduce` stops at the first output that misses its reference beyond the tolerance, so the dashboard and memo can only show numbers that passed.

| Folder | Contents |
| --- | --- |
| `data/v1` | Frozen inputs: market, portfolio, history, stress scenarios |
| `engine/` | Track A: pricing, Greeks, VaR, backtests, credit simulation |
| `mrm/` | Track B: calibration, statistical tests, comparison with the reference |
| `dashboard/` | Track C: the page, its data copy, and the curves in `supplement/` |
| `docs/` | Track C: the memo (`mrm_report.tex`, and a compiled `mrm_report.pdf`) and its number generator. `figures/` holds Track B's charts and tables. `contract/` is frozen, and so is `SPEC.md` |

## Design choices worth knowing

- **Real 10-day moves, not √10.** Scaling the 1-day number comes out low for VaR and high for ES on this book, and 500 overlapping days are too few to establish either gap. Real moves are used because they assume nothing about how one day follows another.
- **Gaussian base, Student-t range.** The two copulas share the same default probabilities and differ only in how defaults cluster. The data cannot settle which is right, so both numbers are always shown.
- **Importance sampling tilts states as well as factors.** Tail losses here come from single names. Making the economy worse in the simulation does not make one named company default.
- **Findings do not break the build, integrity failures do.** If a failed backtest stopped the build, the quickest repair would be to loosen the test.
- **The page never simulates.** It selects, adds and interpolates published numbers, then checks 18 of them against the files and prints the outcome at the bottom.

## The dashboard's extra curves

The contract files hold one loss histogram, for the Gaussian copula, and correlation stresses at a few points. A copula toggle and a correlation slider need more. `dashboard/tools/supplement.py` computes the missing curves from `data/v1` with the same formulas and the same random numbers. Each run or curve shares at least one number with the contract, and `dashboard/publish.py` compares all 152 shared numbers before it copies anything. Rerun it with `make supplement` if the inputs change.

## The live page

GitHub Pages serves the dashboard at [ayaanokoji792.github.io/veririsk-mrm/dashboard](https://ayaanokoji792.github.io/veririsk-mrm/dashboard/), from the root folder of the main branch. Every push to main republishes it. `dashboard/data` is committed on purpose, because Pages serves only committed files.

To publish a fork, open Pages in its Settings, choose "Deploy from a branch", then the main branch and the root folder.

## Known limits

The memo lists them in full. The main ones: plain historical simulation reacts late to volatility jumps, two names dominate the capital tail, the copula's tail weight is assumed and not estimated, and nobody outside the project has reviewed the specification that all three programs follow.

## License

[MIT](LICENSE). The dashboard includes Chart.js, also under the MIT license, with its notice in `dashboard/vendor/chart-LICENSE.md`.
