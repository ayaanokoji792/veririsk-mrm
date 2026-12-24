# mrm: validation, challenger models and stress tests

Track 2 of veririsk-mrm. It checks the engine's numbers with programs written from `SPEC.md` alone, and measures what the reference results do not contain. Everything runs on synthetic data.

## Run it

From the repository root. Needs `uv` and Python 3.12.

```bash
uv run --project mrm --locked python -m mrm full --data data/v1 --run docs/contract/golden --contract docs/contract --out docs/figures
uv run --project mrm --locked python -m pytest -q mrm/tests
```

`--run` takes any folder with the 15 contract files: `docs/contract/golden`, or `out/run` once the engine has written it. The full run takes about ten minutes on four cores. `mrm challenge --only market backtest` runs single stages.

The Makefile calls `check-contract`, `gen-data`, `calibrate`, `corr-stress`, `compare` and `validate`. Exit codes are 0 success, 1 a check failed, 2 malformed input, 3 internal error.

## What is in it

| Module | Job |
| --- | --- |
| `reprice` | Vectorised pricer, and a second route by numerical integration that uses no closed form |
| `market` | 1-day and 10-day VaR and ES, backtest, P&L explain, Greeks |
| `credit` | Migration simulation, naive and importance sampled, path by path on the contract's random numbers |
| `analytic` | The same loss distribution by Fourier inversion, for any degrees of freedom |
| `backtests` | Kupiec, Christoffersen, traffic light, Acerbi-Szekely, with exact p-values |
| `corr_stress`, `scenarios` | Correlation breakdown; curve, spread, vol and joint shocks |
| `convergence` | Error over 48 replications, naive against importance sampling |
| `calibrate`, `generator`, `contract`, `compare` | Inputs, rebuilt data, comparison under `tolerances.json` |
| `validate` | The 47 contract tests, into `validation.json` |
| `challenge`, `findings`, `figures` | Run everything, write the discrepancy register, draw the charts |

## Why two kinds of challenger

**Replication** repeats the specification's method on the same random numbers. Any difference is a bug, in one program or the other, because there is no sampling noise to hide behind. It cannot find a flaw in the method, since both programs share it.

**An alternative method** reaches the same number by a different road. It is less exact, but it can catch what replication cannot. Bond and CDS prices are integrated numerically. The credit tail is computed without simulating a single loss: given the sector factors, issuers are independent, so the portfolio's characteristic function is a product, and one inverse FFT gives the whole distribution.

The rule carries over to other models. Replicate to test the code, then change the method to test the idea.

## Choices worth knowing

- **Exact p-values, not chi-square tables.** At 250 days a chi-square Kupiec test rejects 9.5% of correct 99% models, because the exception count is small and discrete.
- **Null data and a seeded defect.** The suite must pass a history where the model is right and reject a VaR cut by 30%. A test that has never failed proves little.
- **The square-root rule.** The gap to real 10-day moves is split into two parts: ten real days added up, and curvature. A block bootstrap with 25-day blocks then asks whether 500 days can establish it.
- **Copula uplift.** Student-t and Gaussian runs use the same factor scenarios, so most of the numerical error cancels in the ratio. The marginal default probabilities do not change; only joint extremes do.
- **Concentration.** Contributions to ES add up exactly. Removing a name answers another question, because the tail then moves to other names, so both are reported.
- **Convergence.** The error is the spread of 48 independent runs. The error that a single run reports about itself is tested against it.

## Output, in docs/figures

| File | Content |
| --- | --- |
| `var_es_backtest.png` | VaR, ES and exceptions, main and null history |
| `loss_distribution_copula.png` | Gaussian against Student-t, and uplift by degrees of freedom |
| `concentration_waterfall.png` | Issuer contributions to the economic capital tail |
| `convergence_error.png` | Error against paths |
| `stress_heatmap.png` | Stress P&L by class and book |
| `data/summary.json`, `data/findings.json` | Headline results; discrepancies with evidence and suggested action |
| `data/validation.json` | The 47 contract tests, in the contract's schema |
| `data/replication.json`, `data/rebuilt/` | Every contract file rebuilt here, and its comparison with the reference |
| `data/sr_26_2_map.csv` | SR 26-2 sections, their SR 11-7 counterparts, and the evidence for each |
| other `data/*.csv`, `data/*.json` | The table behind each chart and each finding |

The joint shock "All classes fall together" is rates +150 bp, spreads x 1.75, equity -20% and vol x 1.5. All shocks outside `stress.json` are set in `scenarios.py`, stylised and not taken from market data.

## Limits

- The author of this suite read the specification and the reference numbers, and did not read the reference model's code or the engine's. The formulas still come from one specification: an error in the text would be shared by all three programs.
- The Student-t copula is symmetric. It makes joint booms as likely as joint busts, so the uplift is not a statement about downside dependence alone.
- Data are synthetic, so outcomes analysis tests the suite and the method, not a real portfolio.
- SR 26-2 is mapped by section from the published attachment. The mapping is a working aid, not legal advice.
