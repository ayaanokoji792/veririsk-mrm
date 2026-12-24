# veririsk-mrm: specification and repository contract, v1

This contract lets three tracks build at the same time: the C++20 engine, the Python calibration and validation suite, and the dashboard with its LaTeX report. They share files, never code. The files, their columns, every formula and every tie-breaking rule are fixed here, and frozen reference results show each track whether it has built the right thing.

```text
data/v1  --->  engine (C++20)  --out/run/*.csv-->  mrm validate  --validation.json-->  dashboard, PDF report
   |                                                    ^
   +------>  mrm calibrate  --out/calib/*---------------+
```

Everything is synthetic. No step calls an outside data source.

**Text revision, 24 December 2026.** Section 1 (layout), the dashboard and report part of section 7, section 8 and section 11 now describe the repository as it was built. No formula, file format, tolerance or reference number changed, so this is still contract v1. Track B's check of this text found ten discrepancies, listed in `docs/figures/data/findings.json`. The wording that they quote is left as it was, so that each entry can be traced.

## Read this first: where the brief and current rules differ

| Topic | In the brief | What this contract does | Why |
| --- | --- | --- | --- |
| Validation guidance | SR 11-7 | The report follows SR 26-2 and its last section maps each part to SR 11-7 | SR 26-2 replaced SR 11-7 on 17 April 2026. Conceptual soundness, outcomes analysis and ongoing monitoring all remain, so the tests are the same |
| VaR, ES and IRC together | One set of measures | Computes all three and labels which rulebook each belongs to | 99% 10-day VaR and the IRC are the older Basel 2.5 measures. 97.5% ES comes from the newer framework, which replaces the IRC with a default risk charge. The US agencies finalised their version on 10 December 2026, effective 1 January 2028 |
| ES | 97.5%, 10-day | One 10-day horizon for every factor | The newer rules add longer liquidity horizons and a stressed calibration. This is therefore an ES, not a capital number |
| Scope of VaR | A trading and banking book | VaR, ES, backtests and P&L explain are reported for the trading book. market_risk.csv also gives both measures at 97.5% and 99% for the banking book, for information | Market risk capital covers the trading book. Economic capital covers the credit positions in both |

## Conventions that every track shares

| Item | Rule |
| --- | --- |
| Money | USD, double. PV is dirty and seen from the bank |
| Loss | L = −(change in PV), so a loss is positive |
| Time | t(d) = (d − asof) in days / 365 |
| Rates and spreads | Decimals, continuously compounded. 1 bp = 0.0001 |
| Confidence level | An integer in basis points: 9900, 9750, 9990. Ranks are computed in integers, because 0.99 × 500 is not reliably 495 in floating point |
| Sensitivity | Change in PV for a +1 move in the factor: 1 USD of spot, 1 vol point (0.01), or 1 bp. A long bond therefore has a negative DV01. One sign rule means P&L explain is a plain sum of sensitivity × move |
| Notional sign | Bond: + is long. CDS: + is protection bought. Swap: + pays fixed. Option: quantity in shares, + is long |
| Rating order | AAA, AA, A, BBB, BB, B, CCC, D |
| Market factor order | 10 OIS zeros, 7 × 5 credit spreads, 4 spots, 4 × 4 × 5 vols: 129 columns, in the order of the header of history.csv |
| Risk classes | IR = `ois:*`, CR = `cr:*`, EQ = `eq:*`, VOL = `iv:*` |
| Normal functions | Φ through erfc. Φ⁻¹ by Wichura's AS 241 or any method with relative error below 1e-14 |

## 1. Repository layout

```text
veririsk-mrm/
├── Makefile                       one entry point: make reproduce
├── README.md  LICENSE            the overview, and the MIT license
├── SPEC.md                        this contract (FROZEN, like docs/contract)
├── data/v1/                       FROZEN inputs
│   ├── config.json market.json portfolio.json stress.json quotes.json generator.json
│   └── history.csv history_null.csv rating_events.csv sector_returns.csv
├── docs/
│   ├── contract/                  FROZEN: a change needs all three tracks and a version bump
│   │   ├── tolerances.json  SHA256SUMS (written by the first make bless)
│   │   ├── schemas/{market,portfolio,config,stress,quotes,validation}.schema.json
│   │   └── golden/                reference results: 15 CSV files, vectors.json, validation.json
│   ├── figures/                   Track B: five charts, and data/ with the tables behind them
│   └── mrm_report.{tex,pdf}  make_numbers.py  benchmarks.json   Track C: the memo and its numbers
├── engine/                        Track A, C++20, standard library only
│   ├── CMakeLists.txt  README.md  tools/{toolcheck.sh,versions.txt}
│   ├── include/veririsk/  src/    the library, the vector kernels and main.cpp
│   ├── tests/{vectors,pricers,greeks,quantile,credit,threads,contract,golden}_test.cpp
│   └── bench/  results/           the microbenchmark, and the measured CSV files
├── mrm/                           Track B, Python 3.12
│   ├── pyproject.toml  uv.lock  README.md
│   ├── src/mrm/{__main__,contract,generator,calibrate,philox,reprice,market,credit,analytic}.py
│   ├── src/mrm/{backtests,corr_stress,scenarios,convergence,validate,compare,challenge,findings,figures}.py
│   └── tests/
├── dashboard/                     Track C: index.html, css/, js/, data/, supplement/, publish.py, tools/, tests/, vendor/
└── out/                           generated, git-ignored: run/, calib/, report/, validation.json
```

| Track | Owns | Starts from, before the others exist | Is done when |
| --- | --- | --- | --- |
| A. Engine | engine/ | data/v1, golden/vectors.json | `mrm compare` passes on every CSV it writes |
| B. Calibration and validation | mrm/, docs/figures/ | data/v1, golden/*.csv in place of engine output | It reproduces data/v1 and golden/validation.json |
| C. Dashboard and report | dashboard/, docs/mrm_report.tex, docs/make_numbers.py | golden/*.csv and golden/validation.json | Both build from golden/ alone, and again from out/ |

Nobody edits `SPEC.md`, `docs/contract` or `data/v1` alone. Track C needs no numbers from the other two until the last day, because the golden files have the same names and columns as the real output.

### Commands

Every engine command also takes `--config`, `--market`, `--portfolio` and `--out DIR`.

| Command | Extra input | Writes to out/run |
| --- | --- | --- |
| `veririsk price` | | positions.csv, buckets.csv, ladder.csv |
| `veririsk market` | history.csv | market_risk.csv, scenarios.csv |
| `veririsk backtest` | both histories | backtest.csv |
| `veririsk explain` | history.csv | explain.csv |
| `veririsk stress` | stress.json | stress_positions.csv |
| `veririsk credit` | stress.json | credit.csv, credit_contrib.csv, credit_hist.csv, pilot.csv |
| `veririsk converge` | | convergence.csv |
| `veririsk bench` | | benchmark.csv |
| `veririsk selftest` | vectors.json | nothing |
| `mrm check-contract`, `gen-data --check`, `compare` | contract files | nothing |
| `mrm calibrate` | data/v1 | out/calib/market.json, out/calib/fit.json |
| `mrm corr-stress` | scenarios.csv, stress.json | class_corr_stress.csv |
| `mrm validate` | out/run, out/calib | validation.json |

Exit codes: 0 success, 1 a check failed, 2 malformed input, 3 internal error.

### Output columns

| File | Columns | One row per |
| --- | --- | --- |
| positions.csv | id, type, book, pv, then delta, gamma, vega, dv01, cs01 three times with prefixes a_ (analytic), b_ (bumped, smile held by strike) and r_ (bumped, risk-factor convention) | position, in portfolio order |
| buckets.csv | id, factor, sens | position and market factor. Values below 1e-6 in size are left out |
| ladder.csv | book, grid, x, y, pnl | node of a full-revaluation grid. grid is spot_vol or rate_spread |
| scenarios.csv | book, horizon, scenario, date_from, date_to, pnl, pnl_ir, pnl_cr, pnl_eq, pnl_vol | historical scenario, 1 is the oldest |
| market_risk.csv | book, horizon, measure, alpha_bp, value, ci_lo, ci_hi | VaR or ES number. ES has no interval |
| backtest.csv | history, date, next_date, var_9900, var_9750, es_9750, pnl | day. history is main or null |
| explain.csv | book, date, next_date, pnl, alone_* × 4, expl_* × 4, cross, residual | day |
| stress_positions.csv | scenario, id, pv_base, pv_stress | scenario and position |
| class_corr_stress.csv | scenario, horizon, var_9900, es_9750 | scenario, plus `none` and `comonotone` |
| credit.csv | measure, copula, scenario, method, n, replication, var_9990, se, ci_lo, ci_hi, es_9990, el, capital, mean_loss, mean_se | simulation |
| convergence.csv | the first eleven columns of credit.csv | simulation, replications 1 to 48 |
| credit_contrib.csv | measure, issuer, es_9990 | issuer. Sums to the ES |
| credit_hist.csv | measure, bin_lo, bin_hi, count | bin of the naive run. Losses outside the bins are dropped |
| pilot.csv | measure, x, mu_1 to mu_6 | EC, IRC |
| benchmark.csv | obligors, n, var_9990, se, ci_lo, ci_hi, limit, gap | portfolio size |

**CSV rules.** ASCII, LF, a final newline, no quotes or spaces, header exactly as in the golden file. Floats are the shortest text that reads back to the same double (`std::to_chars`, Python `repr`). NaN and infinity are errors, exit code 3.

**Comparison.** `tolerances.json` names the key columns and tolerances of each file. Closed-form numbers must agree to 1e-8 relative or better. Simulated numbers must agree to 1e-7, which is possible because the random numbers are part of the contract.

## 2. Data

### Portfolio

`portfolio.json` holds 32 issuers and 66 positions. This table shows every position field; the JSON schema gives types and ranges and rejects unknown fields.

| Type | Count | Fields besides id, type, book |
| --- | --- | --- |
| BOND, fixed-rate corporate | 36 | issuer, notional, coupon, freq, maturity, recovery, basis_bp |
| IRS, fixed against overnight | 8 | notional, fixed_rate, freq, start, maturity, float_accrued |
| EQOPT, European | 10 | underlying, cp, strike, expiry, quantity |
| CDS, 100 or 500 bp coupon | 12 | issuer, notional, coupon, maturity, recovery |

- **Issuers:** id, rating, sector, rho, spread_mult. There are 3 AAA, 4 AA, 6 A, 8 BBB, 5 BB, 3 B, 2 CCC and 1 D.
- **rho** is the asset correlation, set by the Basel formula 0.12·w + 0.24·(1 − w) with w = (1 − e^(−50·PD))/(1 − e^(−50)).
- **spread_mult** scales the rating curve for one issuer, before and after a migration.
- **The option book is net short volatility**, so that a crisis hurts it. A book that gains in a crash would make the stress tests meaningless.
- **Two banking positions are very large** (ISS10 and ISS19). They carry about 73% of the economic capital tail, so name concentration is visible in every credit view.

### Market

`market.json` holds, for 30 June 2026:

- **ois:** zero rates at 0.25, 0.5, 1, 2, 3, 5, 7, 10, 20 and 30 years.
- **credit:** spreads s for AAA to CCC at 1, 3, 5, 7 and 10 years, and the quote recovery R_q = 0.40.
- **equity:** four names, each with spot, dividend yield and a vol grid at 0.25, 0.5, 1 and 2 years × log-moneyness −0.2 to 0.2.
- **sectors, sector_corr:** six sectors and their 6 × 6 correlation Ω.
- **transition:** the annual generator G, and the matrices P(1y) = e^G and P(3m) = e^(G/4).

Storing G is a deliberate choice. A quarterly matrix taken as the fourth root of an annual one can have negative entries. Starting from a generator, every horizon is a valid matrix and the four quarters multiply back to the year.

```json
{"id": "BND018", "type": "BOND", "book": "banking", "issuer": "ISS16", "notional": 20000000,
 "coupon": 0.0475, "freq": 2, "maturity": "2029-03-20", "recovery": 0.4, "basis_bp": 7.0}
```

### Rules that a schema cannot express

`mrm check-contract` tests these, and the engine refuses the same inputs with exit code 2.

1. Tenors increase. s(T)·T never decreases in T, and spreads rise strictly from AAA to CCC.
2. Total variance σ²T never decreases in T, and call prices on the grid are convex in strike. This rules out calendar and butterfly arbitrage at the nodes.
3. Ω and every class_corr are symmetric with unit diagonal and smallest eigenvalue at least 1e-8.
4. Each row of P sums to 1 within 1e-12, D is absorbing, P(3m)⁴ = P(1y) within 1e-10, and a worse rating always has the larger probability of ending at or below any given state.
5. Ids are unique, every issuer and underlying exists, and every maturity is after asof.
6. No CDS on an issuer already in default.
7. A swap's start is a whole number of periods before its maturity. A swap that has not started has float_accrued = 1.
8. The last row of history.csv equals market.json exactly.

### How the synthetic data is made

`gen-data --check` must rebuild the generated files byte for byte from `generator.json`, which holds every constant. Portfolio, stress scenarios and the static fields of the market are authored, not generated.

**Random numbers.** All tracks use Philox4x64-10, a counter-based generator: the draw is a function of its coordinates, so it does not depend on the number of threads or the order of loops. With the 256-bit counter (block, step, path, 0) and the key (seed, stream + 256·replication), each block gives four 64-bit integers x. Dimension d of a path is integer d mod 4 of block ⌊d/4⌋.

```math
u=\frac{\lfloor x/2^{12}\rfloor+\tfrac12}{2^{52}}\in(0,1),\qquad z=\Phi^{-1}(u)
```

Shifting by 12 bits rather than 11 matters: with 11, the added half is lost to rounding for large x and u can equal 1. NumPy's own Philox increments its counter before the first draw, so `Philox(counter=c)` returns block c + 1. `vectors.json` pins both.

| Stream | Used for | Stream | Used for |
| --- | --- | --- | --- |
| 1, 2 | EC and IRC, all methods and scenarios | 100, 101 | history, history_null |
| 3, 4 | EC and IRC pilots | 110, 111 | rating events, sector returns |
| 6, 7 | benchmark run and pilot | 120 | simulated p-values |

**Market history.** 1,511 weekdays ending on asof. Day t uses path = t, step = 0 and 31 dimensions: d = 0 for the regime, 1 to 5 for the drivers (level, slope, credit, equity, vol), 6 to 15 for the zero tenors, 16 to 22 for the ratings, 23 to 26 for the spots and 27 to 30 for the vols. Day 0 has every state at 0 and uses no draws. From day 1, the regime switches first (calm to stress if u₀ < 0.01, stress to calm if u₀ < 0.04). Then, with m = 1 in calm and 2.5 in stress, and Λ the Cholesky factor of that regime's driver correlation:

```math
f=m\,\Lambda z_{1..5},\quad a\leftarrow.99a+.0005f_1,\quad b\leftarrow.99b+.0003f_2,\quad c\leftarrow.98c+.018f_3,\quad v\leftarrow.97v+.035f_5
```

```math
z(T)=z_0(T)+a+b\frac{\ln(T/5)}{\ln 6}+n_T,\qquad s_r(T)=s_{0,r}(T)\,e^{\beta_r c+n_r},\qquad \ln S\leftarrow\ln S+.009(\beta_S f_4+z_S)
```

```math
\sigma(T,k)=\Bigl[\mathrm{atm}+\tfrac{.01}{3}\log_2\tfrac{T}{.25}+\sqrt{\tfrac{.25}{T}}\,(-.30k+.40k^2)\Bigr]\exp\Bigl((v+n_S)\sqrt{.25/T}\Bigr)
```

The noise terms n are n_T ← .95 n_T + .00005 z, n_r ← .98 n_r + .006 z and n_S ← .95 n_S + .01 z. Each spot path is then scaled so that its last value is the spot in generator.json. Values are rounded as floor(10^d·x + ½)/10^d with d = 8 for rates and spreads, 4 for spots and 6 for vols, and printed with exactly d decimals. The rounding is what makes byte equality realistic across machines.

**history_null.csv** is the same recipe on stream 101 with the regime switched off. A VaR model should pass on it. It tests the validator rather than the model.

**Calibration inputs**

- **quotes.json** comes from market.json through the formulas in section 3: par OIS rates, par CDS spreads on a quarterly grid of exactly 0.25 years with R = R_q and spread_mult 1, both rounded to 12 decimals, and prices for one share of the option at each grid node (a call if k ≥ 0, otherwise a put), rounded to 10.
- **rating_events.csv** simulates 4,000 issuers for 10 years from G. Issuer o starts in state o mod 7 and uses path = o. Event e, counted from 0, uses step = e: the wait is −ln(u₀)/(−G_ss) rounded to 8 decimals, and u₁ picks the destination by inverse CDF in rating order. An event at or after year 10 is dropped and ends the path.
- **sector_returns.csv** holds 520 weekly returns 0.025·L_Ω z, with path = week from 0, rounded to 8 decimals.

## 3. Pricing

**Curves.** Everything is linear in the inputs, which is why both languages get the same numbers.

```math
P(t)=e^{-\ell(t)},\quad \ell(t)\text{ piecewise linear through }(0,0),(T_k,z_kT_k)
```

```math
Q(t)=e^{-H(t)},\quad H(t)\text{ piecewise linear through }(0,0),\Bigl(T_k,\frac{m_i s_r(T_k)T_k}{1-R_q}\Bigr)
```

Beyond the last tenor the last zero rate or spread is held flat, so ℓ(t) = z_last·t. Here m_i is spread_mult and r is the issuer's rating. If a shock makes H decrease between knots, each knot is raised to the running maximum, so a default probability is never negative. The spread s is a risk factor with an exact default probability, and it equals the par CDS spread only to first order: the BBB 5-year point is 114.9 bp against a par quote of 111.2 bp.

**Schedules.** Step back from maturity by 12/freq months, keeping the maturity's day or the last day of a shorter month, until the first date on or before asof. That date is U₀ and the later ones are U₁ to U_n. There is no business-day adjustment. A payment on asof itself counts as paid.

**Three integrals.** Between knots the forward rate and the hazard are constant, so the default legs have closed forms. No time grid is needed, and there is no discretisation error to argue about.

```math
M_k(x)=\int_0^1y^ke^{-xy}\,dy,\qquad M_0=\frac{1-e^{-x}}{x},\qquad M_k=\frac{kM_{k-1}-e^{-x}}{x},\qquad M_k=\sum_{n=0}^{20}\frac{(-x)^n}{n!\,(n+k+1)}\ \text{ if }|x|\le1
```

The knots are 0, T, every zero and credit tenor below T and, for a CDS, every coupon date. On a segment from a to a + δ, let D = P(a)Q(a), ΔH the rise in H, and x = Δℓ + ΔH. Then the protection leg per unit is

```math
I=\int_0^T P\,(-dQ)=\sum_{\text{segments}}\Delta H\,D\,M_0(x)
```

**Corporate bond**, with coupon c, recovery R on face, and b = basis_bp added to the discount rate (ℓ(t) + b·t):

```math
V=N\Bigl[\frac{c}{\mathit{freq}}\sum_{i\ge1}P(U_i)Q(U_i)+P(T)Q(T)+R\,I\Bigr],\qquad V=N R\ \text{ if the issuer is in default}
```

**CDS**, protection bought, coupon c, accrual y = 365/360 and u_s the start of the coupon period that contains the segment:

```math
V=N\Bigl[(1-R)I-c\,y\sum_i(U_i-U_{i-1})P(U_i)Q(U_i)-c\,y\sum_{\text{segments}}\Delta H\,D\bigl((a-u_s)M_0(x)+\delta M_1(x)\bigr)\Bigr]
```

**Interest-rate swap**, pay fixed at rate K. The floating leg is compounded overnight, so it telescopes. A is float_accrued, the growth already locked in since the last reset, or P(start) if the swap has not started:

```math
V=N\Bigl[A-P(T)-\frac{K}{\mathit{freq}}\sum_{i\ge1}P(U_i)\Bigr]
```

For a swap that has not started, U₀ is the start date.

**European option**, quantity q_n, with r = z(T), F = S·e^((r−q)T), k = ln(K/F) and w = +1 for a call, −1 for a put:

```math
V=q_n\,w\,e^{-rT}\bigl[F\,\Phi(wd_1)-K\,\Phi(wd_2)\bigr],\qquad d_{1,2}=\frac{-k}{\sigma\sqrt T}\pm\frac{\sigma\sqrt T}{2}
```

**Vol lookup.** At each expiry node, interpolate σ linearly in k and hold it flat outside ±0.2. Then interpolate total variance σ²T linearly in T, and hold σ flat outside 0.25 to 2 years. The grid is by moneyness, so it moves with spot. Section 6 shows why that matters.

## 4. Historical VaR and expected shortfall

**Shocks.** With base state x⁰ and history X, scenario j = 1 to 500 over h days uses the last 500 end dates b:

```math
x^{(j)}=x^0+(X_b-X_{b-h})\ \text{ for zero rates},\qquad x^{(j)}=x^0\,\frac{X_b}{X_{b-h}}\ \text{ for spreads, spots and vols}
```

Zero rates move by differences because they can be near zero. The rest move by ratios, which keeps them positive. The shock is instantaneous: maturities do not shorten. Each scenario gives P&L = V(x^(j)) − V(x⁰) by full revaluation of every position.

**10 days.** Use real 10-day moves (h = 10, overlapping), not 1-day VaR × √10. On this book the two give 9.49m and 8.75m USD. Scaling assumes independent days and a linear book, and neither holds here. The cost is that overlapping windows contain only about 50 independent 10-day periods, so the interval printed next to the number understates the real uncertainty.

**VaR.** Sort losses in increasing order. With n = 500 and a in basis points:

```math
\mathrm{VaR}=L_{(k)},\qquad k=\bigl((n+1)\,a+9999\bigr)\ \mathrm{div}\ 10000
```

The usual k = ⌈nα⌉ gives rank 495. A new loss from the same distribution then exceeds VaR with probability 6/501 = 1.20%, not 1%. Over 1,000 days that is 12 expected exceptions, so the backtest would be biased against a correct model. Rank 496 gives 5/501 = 0.998%.

**Expected shortfall**, with k* = (n·a + 9999) div 10000 and α = a/10000. This is the Acerbi-Tasche form, which stays coherent when nα is not a whole number (487.5 here):

```math
\mathrm{ES}=\frac{1}{n(1-\alpha)}\Bigl[\sum_{i>k^*}L_{(i)}+(k^*-n\alpha)\,L_{(k^*)}\Bigr]
```

**Interval.** ci_lo and ci_hi are order statistics at ranks B⁻¹(0.025) and B⁻¹(0.975) + 1, capped at n, where B is the Binomial(n, α) distribution function. It needs no assumption about the shape of the tail.

**Backtest.** For each of the last 1,000 days t, take the market of day t as x⁰ and the 500 one-day shocks that end on or before t. Record both VaRs and the ES, then the actual change V(X_{t+1}) − V(X_t). Positions and times to maturity stay as at asof throughout, so the P&L contains no carry or ageing. The 10-day VaR is not backtested directly: 1,000 days hold only 100 separate periods.

## 5. Credit migration and default

**Drivers.** Issuer i in sector g(i) has asset return X_i. L is the Cholesky factor of Ω and Z ~ N(0, I₆), so ψ_i is a standard normal sector factor:

```math
\psi_i=(LZ)_{g(i)},\qquad X_i=\sqrt{\rho_i}\,\psi_i+\sqrt{1-\rho_i}\,\varepsilon_i
```

**States.** Number the end states from worst to best: 0 = D, 1 = CCC, up to 7 = AAA. For an issuer rated r, θ_k = Φ⁻¹(P(end in state k or worse)), and θ_7 = ∞. Conditional on Z the issuers are independent, with cumulative probabilities

```math
C_{ik}(Z)=\Phi\!\left(\frac{\theta_{ik}-\sqrt{\rho_i}\,\psi_i}{\sqrt{1-\rho_i}}\right),\qquad p_{ik}=C_{ik}-C_{i,k-1},\qquad \text{state}=\#\{k<7:\ u_i>C_{ik}\}
```

This is the Merton threshold rule X_i ≤ θ_ik, written in the form that importance sampling needs.

**Losses.** Precompute V for every position under every rating, once, at today's market. A migration to rating j loses V(r) − V(j). Default loses V(r) − NR for a bond and V(r) − N[(1 − R) − c·y·(0 − U₀)] for a CDS, which pays the accrued coupon. Recovery is random and falls in bad years, with R̄ the position's recovery, σ_R = 0.5 and ρ_R = 0.3:

```math
R=\Phi\bigl(\Phi^{-1}(\bar R)\sqrt{1+\sigma_R^2}+\sigma_R G_i\bigr),\qquad G_i=\sqrt{\rho_R}\,\psi_i+\sqrt{1-\rho_R}\,\xi_i,\qquad \mathbb E[R]=\bar R
```

There are two reasons for this form. Its mean is exactly R̄, so changing σ_R changes risk but not the average. It also makes the loss distribution smooth: with constant recovery the loss jumps between discrete values, and a standard error for a quantile is not well defined.

**Dimensions.** In each step, d = 0 to 5 is Z. The i-th included issuer, counted from 0 in portfolio order, uses d = 6 + 2i for ε and d = 7 + 2i for ξ. Issuers in D, and issuers with no position in the books covered, are not included. An issuer in D has no further loss.

| | Economic capital (EC) | Incremental risk charge (IRC) |
| --- | --- | --- |
| Books | trading and banking | trading |
| Steps | 1 step with P(1y) | 4 steps with P(3m) |
| Between steps | | Every position returns to its original rating: a constant level of risk with a 3-month liquidity horizon |
| Loss | sum over issuers | sum over issuers and steps |
| Capital | VaR at 99.9% − EL | max(VaR at 99.9%, 0). EL is not deducted |
| Positions | bonds and CDS | the same |

Swaps and equity options are left out: they are treated as fully collateralised, so counterparty default belongs to a separate model.

**Expected loss** has a closed form, so EC carries no noise from it. Migration losses are probability-weighted sums. For the recovery in default, with Φ₂ the bivariate normal distribution function:

```math
\mathbb E\bigl[R\,1_{\mathrm{default}}\bigr]=\Phi_2\!\left(\Phi^{-1}(\bar R),\,\theta_{i0};\ -\sigma_R\sqrt{\frac{\rho_R\,\rho_i}{1+\sigma_R^2}}\right),\qquad \Phi_2(a,b;r)=\Phi(a)\Phi(b)+\int_0^r\frac{e^{-\frac{a^2-2sab+b^2}{2(1-s^2)}}}{2\pi\sqrt{1-s^2}}\,ds
```

Use 20-point Gauss-Legendre on the integral. This does not hold for the Student-t copula, where EL is the simulated mean.

**Student-t challenger.** Copula `student_t4` runs the same model with 4 degrees of freedom: X_i is divided by √(W/4), with W = −2 ln(u′u″) from the last two dimensions of the step, and θ uses the t₄ quantile. So θ_ik is replaced by t₄⁻¹(·)·√(W/4) in C_ik. With 4 degrees of freedom both have closed forms, which is why 4 was chosen. With α = 4p(1 − p):

```math
t_4^{-1}(p)=\mathrm{sign}(p-\tfrac12)\,2\sqrt{\frac{\cos\bigl(\tfrac13\arccos\sqrt\alpha\bigr)}{\sqrt\alpha}-1}
```

### Importance sampling

A 99.9% loss is seen once in 1,000 paths. Importance sampling makes those paths common and corrects with weights. It uses two changes together, following Glasserman and Li, extended here from default-only to all eight states and to short positions.

**First, shift the factors.** Draw Z ~ N(μ, I), so bad years are more common.

**Second, tilt the states.** Given Z, let l_ik be issuer i's loss in state k, with default taken at R̄. With sums over issuers and steps:

```math
\Psi(\theta)=\sum_{i}\ln\sum_kp_{ik}e^{\theta l_{ik}},\qquad p^\theta_{ik}=\frac{p_{ik}e^{\theta l_{ik}}}{\sum_jp_{ij}e^{\theta l_{ij}}},\qquad \theta=\begin{cases}0&\text{if }\Psi'(0)\ge x\\ \text{root of }\Psi'(\theta)=x&\text{otherwise}\end{cases}
```

Then sample the state from p^θ with the same u_i. ξ is not tilted.

**Solving for θ.** Ψ′ never decreases, so the root is unique. Solve to |Ψ′(θ)/x − 1| ≤ 1e-12. If Ψ′(500/x) < x, use θ = 500/x. Use Newton inside a bracket, and force a bisection at least every third step. Newton that bisects only when it leaves the bracket can bounce between two points for hundreds of steps: in the check for section 11 that hit 6 paths in 131,072 and moved the EC quantile by 0.007%, far outside the tolerance.

**Third, keep some plain paths.** Paths with index mod 4096 below 512 use μ = 0 and θ = 0. This bounds every weight by 8, so one unlucky path cannot dominate. With S = Σ l over the sampled states and δ = 0.125, every path gets

```math
w=\frac{1}{\delta+(1-\delta)\,e^{\Lambda}},\qquad \Lambda=\mu^\top Z-\tfrac12|\mu|^2+\theta S-\Psi(\theta)
```

with μᵀZ and |μ|² summed over steps. Plain paths also solve for θ, but only to compute this weight. The weight is exact even though recovery is not tilted, because it depends only on what was changed.

**Pilot.** It uses its own stream. Stage A runs paths 0 to 16383 without importance sampling. It takes x_A as the tail quantile at 1% and μ_A as the mean of Z over L ≥ x_A, also averaged over steps. Stage B runs paths 16384 to 32767 with (μ_A, x_A). It takes x as the tail quantile at 0.1% and μ as the weighted mean of Z over L ≥ x, averaged over steps. The main run uses that x and μ.

**Shifting the factors alone does not work here.** Measured by the reported standard errors, it cut the variance 1.4 times for EC and raised it for IRC. With the tilt, the measured gain is about 75 times for EC and 46 times for IRC. Tail losses in this book come largely from single names, and a factor shift cannot make a single name default.

**What the run contains.** For each measure credit.csv has five rows, all with replication 0: Gaussian naive, Student-t naive, Gaussian importance sampling, and Gaussian importance sampling under each stress scenario. Each stress row has its own pilot. credit_contrib.csv and pilot.csv come from the base importance sampling run. credit_hist.csv has 65 equal bins from −10m to 120m USD, closed on the left.

### Estimators and errors

**Tail quantile.** Sort losses from largest to smallest and add up w/n. The quantile at tail probability τ is the first loss at which the running sum exceeds τ. Divide by n, not by the sum of weights.

```math
\hat q(\tau)=L_{[j]},\quad j=\min\Bigl\{j:\tfrac1n\sum_{i\le j}w_{[i]}>\tau\Bigr\},\qquad \widehat{\mathrm{ES}}=\hat q+\frac{1}{\tau n}\sum_pw_p\,(L_p-\hat q)^+
```

**Standard error of the 99.9% quantile.** Let s be the standard error of the tail probability at q̂. Turn the interval for the probability into one for the quantile:

```math
s^2=\frac1n\Bigl[\overline{y^2}-\bar y^2\Bigr],\quad y=w\,1\{L>\hat q\},\qquad [\,\hat q(\tau+1.96s),\ \hat q(\tau-1.96s)\,],\qquad \mathrm{SE}=\frac{\text{width}}{3.92}
```

For naive sampling this is s = √(τ(1 − τ)/n). The textbook formula s/f(q) needs the loss density at the quantile, which is the hardest thing to estimate in this tail. The interval needs only sorted losses.

**The reported SE is itself tested.** Forty-eight independent replications give the real spread. For importance sampling the reported SE is 77% to 100% of that spread, so it is a little optimistic. Validation therefore uses the spread across replications, and the single-run SE is a diagnostic.

**Contributions.** Issuer i's share is Σ w L_i / Σ w L over paths with L ≥ q̂, multiplied by the ES, so the shares add up exactly.

**Threads.** Work is split into blocks of 4,096 paths. Losses are stored by path index and sums are taken in block order, so results do not depend on the number of threads.

## 6. Greeks and P&L explain

**Analytic Greeks.** Rates and spreads move in parallel, which adds bt to ℓ(t) and κbt to H(t), with κ = m_i/(1 − R_q). Define for each segment, with D, δ, x and ΔH as in section 3:

```math
A=\int uP(-dQ)=\sum\Delta H\,D(aM_0+\delta M_1),\qquad B=\int PQ\,du=\sum D\,\delta M_0
```

```math
E=\int(u-u_s)PQ\,du=\sum D\,\delta\bigl[(a-u_s)M_0+\delta M_1\bigr],\quad J=\int u(u-u_s)P(-dQ)=\sum\Delta H\,D\bigl[a(a-u_s)M_0+\delta(2a-u_s)M_1+\delta^2M_2\bigr]
```

Below, sums run over payment dates, D_i = P(U_i)Q(U_i), τ_i = y(U_i − U_{i−1}), and every DV01 and CS01 is multiplied by 0.0001.

| | dV/d(rate) | dV/d(spread) |
| --- | --- | --- |
| Bond | N[−(c/freq)ΣU_iD_i − T·D_n − R·A] | Nκ[−(c/freq)ΣU_iD_i − T·D_n + R(B − A)] |
| CDS | N[−(1 − R)A + c(Στ_iU_iD_i + y·J)] | Nκ[(1 − R)(B − A) + c(Στ_iU_iD_i − y(E − J))] |
| Swap | N[T·P(T) + (K/freq)ΣU_iP(U_i)], minus N·U₀P(U₀) if not started | 0 |
| Option | q_n·w·K·T·e^(−rT)Φ(wd₂) | 0 |

```math
\Delta=q_nwe^{-qT}\Phi(wd_1),\qquad \Gamma=\frac{q_ne^{-qT}\varphi(d_1)}{S\sigma\sqrt T},\qquad \mathrm{vega}=0.01\,q_nSe^{-qT}\varphi(d_1)\sqrt T
```

**Bumped Greeks** use central differences: 1% of spot, 0.01 of vol, 1 bp of rate or spread.

```math
\frac{V(x+h)-V(x-h)}{2h}=V'+\frac{h^2}{6}V'''+O(h^4),\qquad \frac{V(x+h)-2V(x)+V(x-h)}{h^2}=V''+\frac{h^2}{12}V''''+O(h^4)
```

**There are two deltas, and mixing them is the easiest mistake to make here.** The vol grid is indexed by moneyness. When spot moves, a fixed strike moves along the smile.

- **b_** holds the option's own σ fixed while spot moves. It converges to the analytic Greeks and exists to check them.
- **r_** moves the risk factor and reads the vol again from the unmoved grid. This is what historical scenarios do, so P&L explain must use it.

For OPT001 the analytic delta is 213,486 shares and the r_ delta is 236,527, an 11% difference. Explaining P&L with the first would leave a residual that looks like a pricing bug. buckets.csv follows the r_ convention, one factor at a time.

**P&L explain**, day t to t + 1, trading book, with Greeks at day t:

```math
E_c=\sum_{f\in c}\mathrm{sens}_f\,\Delta f+\text{second-order term},\qquad \text{cross}=\Delta V-\sum_cP_c,\qquad \text{residual}=\Delta V-\sum_cE_c=\sum_c(P_c-E_c)+\text{cross}
```

P_c is the full-revaluation P&L when only class c moves. The last equality is an identity, so any residual can be traced to one class or to interaction. Δf is measured in the units of the sensitivity. The second-order terms, per position, are:

- **IR and CR:** ½·V″·(Δ̄)², with V″ from a ±10 bp parallel bump and Δ̄ the curve move interpolated linearly at the position's maturity, flat outside the tenors.
- **EQ:** ½·Γ·(ΔS)² with the r_ gamma.
- **VOL:** none.

## 7. Model validation contract

`mrm validate` reads out/run and out/calib and writes `validation.json`. Every test has an id, a value, a threshold and one of three kinds:

- **integrity:** the software, the numerics or the validator itself is wrong. A failure stops the build.
- **finding:** the model does not describe the data well enough. It is recorded, shown and explained, and the build continues.
- **info:** a sensitivity with no pass or fail.

This split is the main design choice in the suite. If a failed backtest broke the build, the quickest repair would be to loosen the test.

### Backtests

With T days, x exceptions (L_{t+1} > VaR_t, strictly) and p = 1 − α. Every 0·ln 0 is 0.

**Kupiec proportion of failures**, asymptotically χ²(1):

```math
LR_{\mathrm{POF}}=-2\ln\frac{(1-p)^{T-x}p^x}{(1-x/T)^{T-x}(x/T)^x}
```

**Christoffersen conditional coverage.** Let n_ab count moves from state a to state b on consecutive days (1 is an exception), π_01 = n_01/(n_00 + n_01), π_11 = n_11/(n_10 + n_11) and π = (n_01 + n_11)/(T − 1):

```math
LR_{\mathrm{ind}}=-2\ln\frac{(1-\pi)^{n_{00}+n_{10}}\pi^{n_{01}+n_{11}}}{(1-\pi_{01})^{n_{00}}\pi_{01}^{n_{01}}(1-\pi_{11})^{n_{10}}\pi_{11}^{n_{11}}},\qquad LR_{\mathrm{cc}}=LR_{\mathrm{uc}}+LR_{\mathrm{ind}}\sim\chi^2(2)
```

LR_uc is the Kupiec formula on the last T − 1 days only, with x = n_01 + n_11. Using all T days instead breaks the sum, because the two parts then describe different samples.

**Decide on exact p-values, not on χ² tables.** At a 5% level the χ² rule for Kupiec really rejects 9.5% of correct models at T = 250, while the χ² rule for conditional coverage rejects only about 1%.

- **Kupiec:** p = Σ P(X = j) over all j with LR(j) ≥ LR(x) − 1e-10, X ~ Binomial(T, p).
- **Conditional coverage:** p = (1 + #{LR_sim ≥ LR − 1e-10})/20000 from 19,999 simulated series, stream 120, path = series, dimension = day, exception if u < p.

| 99% VaR | Exceptions that Kupiec's χ² rule accepts | Rejects a correct model | Detects a VaR with double the exceptions |
| --- | --- | --- | --- |
| 250 days | 1 to 6 | 9.5% | 24% |
| 1,000 days | 5 to 16 | 5.5% | 78% |

One year of data therefore has little power, which is why the tests use 1,000 days.

**Basel traffic light**, on the last 250 days at 99%:

| Exceptions | 0-4 | 5 | 6 | 7 | 8 | 9 | 10+ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Zone | green | yellow | yellow | yellow | yellow | yellow | red |
| VaR multiplier, current US rule | 3.00 | 3.40 | 3.50 | 3.65 | 3.75 | 3.85 | 4.00 |
| ES multiplier, Basel MAR32 | 1.50 | 1.70 | 1.76 | 1.83 | 1.88 | 1.92 | 2.00 |

**ES backtest.** Counting exceptions says nothing about their size, so ES has its own test, the second statistic of Acerbi and Szekely, on 250 days at 97.5%. Below −0.70 is a finding (5% level):

```math
Z_2=1-\frac{1}{T(1-\alpha)}\sum_t\frac{L_{t+1}\,1\{L_{t+1}>\mathrm{VaR}_t\}}{\mathrm{ES}_t}
```

### Testing the validator

A suite that has only ever said "pass" proves nothing. Two controls are integrity tests:

- **Null data:** on history_null.csv, where the model is right, every backtest must pass.
- **Seeded defect:** VaR multiplied by 0.7 on the main history must be rejected at the 1% level.

### Calibration

| Test | Method | Pass |
| --- | --- | --- |
| CAL-01 OIS curve | Solve each zero in turn from its par quote. Below 1 year the quote is (1/P − 1)/T, otherwise (1 − P(T))/ΣP(i) over whole years | recovers market.json within 1e-10 |
| CAL-02 credit curves | Solve each spread in turn from its par CDS spread | within 1e-10 |
| CAL-03 vols | Invert each option price | within 1e-8 |
| CAL-04 generator | Ĝ_ab = (moves from a to b)/(time spent in a). For defaults use (moves + ½)/(time), because AA has none | smallest two-sided Poisson p-value over the 26 non-zero cells ≥ 0.01/26, with mean G_ab × time |
| CAL-05 correlation | Sample correlation of sector returns. If the smallest eigenvalue is below 1e-8, clip eigenvalues there and rescale to unit diagonal | largest Fisher z over 15 pairs ≤ 3.403 |

The answer is known because the data is synthetic, so calibration is tested against the truth and not only for a good fit. `out/calib/market.json` has the market schema, so the engine can also be run on estimated parameters by hand. The other steps always use data/v1, which keeps the tracks independent.

### Correlation breakdown and regime stress

stress.json holds two scenarios, `gfc_2008` and `covid_2020`. The sizes are stylised, authored for this project and not taken from market data. Each is applied in three ways.

**Full revaluation.** Add ois_add to the zeros, multiply spreads by rating, spots by name and vols by expiry, and add bond_basis_add_bp to every bond. The basis matters because bonds fell against CDS in both episodes, so a CDS hedge fails.

**Class correlation.** Keep each class's own P&L distribution and change only how the four combine. X is the 500 × 4 matrix of class P&Ls and C the target. The method is Iman-Conover, started from the data's own ranks instead of random ones, so no seed is involved:

1. Replace each value of rank i, smallest first, by Φ⁻¹(i/501). Break ties by scenario number. Call this S.
2. Let Q and K be the Cholesky factors of corr(S) and C. Set S* = S·(Q⁻¹)ᵀ·Kᵀ.
3. Reorder each column of X to have the ranks of S*. VaR and ES use the row sums, so cross terms are ignored. The row `none` has the unchanged sums and `comonotone` sorts every column.

**Credit copula.** The losses by rating stay at today's market. The dependence and the probabilities change:

```math
\Omega'=(1-\lambda)\Omega+\lambda\mathbf 1\mathbf 1^\top,\qquad \rho_i'=\rho_i+\kappa(1-\rho_i),\qquad P'=e^{tG'},\qquad \bar R'=\bar R\times m_R
```

Here λ is corr_lambda, κ is rho_kappa and m_R is recovery_mult. G′ multiplies downgrade and default intensities by generator_down_mult and upgrades by generator_up_mult. The matrices P′ are stored in stress.json, so the engine never needs a matrix exponential. Blending Ω with the all-ones matrix always gives a valid correlation matrix. Editing single entries by hand often does not.

### Numerical convergence

For n = 4096, 8192, 16384 and 32768 paths and replications r = 1 to 48 (key stream + 256r, with the pilot's x and μ fixed), `converge` writes every quantile and its SE for both methods. Smaller n are the first paths of the largest run.

| Test | Pass |
| --- | --- |
| Slope of ln(standard deviation across replications) on ln n | −0.5 ± 0.2 |
| Variance reduction: (naive sd / IS sd)², averaged over n | ≥ 10 |
| Mean reported SE / realised sd, importance sampling, n = 32768 | 1 ± 0.35 |
| Naive (2¹⁹ paths) against IS (2¹⁷ paths) | within 4 combined SE |
| Simulated mean loss against closed-form EL | within 4 SE |

**Benchmark with a known answer.** `bench` runs one factor, one step with P(1y), ρ = 0.2 and constant recovery 0.4, on 75, 300 and 1,200 equal obligors rated BBB, BB, B in turn. Each holds an equal share of 1bn USD of a 5% semi-annual bond maturing 2031-06-30, with spread_mult 1 and no basis. It uses 16,384 paths and an equal pilot. As the number of obligors grows, the 99.9% loss must approach the conditional mean loss at the bad-year factor, and at 1,200 the gap must be below 2%:

```math
\lim_{n\to\infty}\mathrm{VaR}_{99.9\%}=\sum_i\sum_kp_{ik}(\psi)\,l_{ik}\quad\text{at}\quad\psi=\Phi^{-1}(0.001)
```

### All tests

| Ids | What | Kind |
| --- | --- | --- |
| CAL-01 to 05 | Calibration, table above | integrity |
| PRC-01 | Bond and CDS prices against Python quadrature, per unit notional ≤ 1e-10 | integrity |
| GRK-01 to 04 | Analytic against bumped: DV01 and CS01 ≤ 5e-6, delta ≤ 1e-3, gamma ≤ 2e-3, vega ≤ 1e-3, relative | integrity |
| PLE-01 to 03 | Residual sd / P&L sd ≤ 5%. Spearman ≥ 0.80 and KS ≤ 0.09 between explained and actual P&L, the green zone of the Basel P&L attribution test | finding |
| BTM-01 to 06 | Main history: Kupiec and conditional coverage at 99% and 97.5%, traffic light, Z₂ | finding |
| BTN-01 to 06, BTD-01 | The same six on null data, and the seeded defect | integrity |
| CRD-01 to 19 | Convergence and benchmark tests are integrity. The t copula and the two stressed copulas are info. golden/validation.json has every id and title | both |
| STR-01, 02 | 10-day VaR under stressed class correlation, over base | info |

### Dashboard and report

**Dashboard.** `dashboard/index.html` is a static page with no build step, and it makes no outside request. `dashboard/publish.py` copies results into `dashboard/data` and calculates nothing. The page never simulates: it selects, adds and interpolates published numbers. Its stress sliders interpolate ladder.csv bilinearly and say so.

| Panel | Reads |
| --- | --- |
| Headline numbers | validation.json, market_risk.csv, credit.csv |
| VaR and ES by risk class | market_risk.csv, scenarios.csv |
| Credit losses, with a copula switch | credit.csv, copula_hist.csv, copula_summary.csv, copula_uplift.csv, fourier_vs_simulation.csv |
| Name concentration | credit_contrib.csv, copula_contrib.csv, portfolio.json |
| Stress sliders and the two scenarios | ladder.csv, class_corr_grid.csv, credit_corr_grid.csv, stress_positions.csv, class_corr_stress.csv, credit.csv |
| Backtest and traffic light | backtest.csv |
| Validation register | validation.json |

Three sources feed it. The contract files come from the run. copula_uplift.csv and fourier_vs_simulation.csv come from Track B, in `docs/figures/data`. The other copula files and the two grids come from `dashboard/tools/supplement.py`, and `publish.py` stops if one of them misses a contract number that it shares. Sensitivities, P&L explain and convergence have no panel of their own: their tests are in the validation register.

**Report.** `docs/make_numbers.py` writes the results into `docs/mrm_report.tex` as a block of LaTeX macros, and into the table in README.md. The text cites its results through those macros, so they cannot drift from the run. Only the two wall times in the README table are typed by hand, in `docs/benchmarks.json`. The memo's sections are: purpose, scope and materiality; conceptual soundness; outcomes analysis and independent challengers; limitations and concentration findings; ongoing monitoring; open findings and actions; and governance with the crosswalk to SR 11-7. It is a demonstration on synthetic data and says so on every page.

## 8. Makefile

`make reproduce` runs these in order of dependency and stops at the first failure. The complete file is in the repository root.

1. `toolcheck`: g++ 13+, CMake 3.28+, uv, latexmk, GNU make 4.3+.
2. `contract`, `data`: schemas and semantic rules, then rebuild the generated inputs and compare them.
3. `engine`: build with `-O3 -ffp-contract=off -fno-fast-math`, unit tests, `selftest`.
4. `calibrate`, `run`: calibration, and the eight engine commands and `corr-stress`, each with its own stamp file.
5. `golden`: compare every CSV with the reference results.
6. `validate`, `dashboard`, `report`.
7. `hashes`: SHA-256 of the results, promised only on the pinned toolchain. It compares nothing until `make bless` has been run once.

```makefile
reproduce: toolcheck contract data engine calibrate run golden validate dashboard report hashes

$(RUNS): $(O)/.engine $(O)/.contract | $(R)
	$(VR) $(ARGS) $(IN) --out $(R)
	touch $@

$(O)/.golden: $(RUNS) $(O)/.corr $(wildcard $(G)/*) $(C)/tolerances.json
	$(MRM) compare --golden $(G) --run $(R) --tol $(C)/tolerances.json
	touch $@

$(O)/validation.json: $(O)/.golden $(O)/.calibrate $(PY_SRC)
	$(MRM) validate --data $(D) --run $(R) --calib $(O)/calib --out $@
```

`-ffp-contract=off` stops the compiler from fusing a multiplication and an addition, which changes last digits between machines. `make bless` rewrites the hashes and is never part of `reproduce`. The first run downloads the pinned Python packages. After that nothing needs a network.

## 9. Reference results

All in millions of USD, from the golden files.

| Measure | Value | 95% interval |
| --- | --- | --- |
| Trading book VaR, 99%, 10-day | 9.49 | 6.75 to 14.16 |
| Trading book ES, 97.5%, 10-day | 9.09 | |
| Trading book VaR, 99%, 1-day | 2.77 | 2.13 to 5.63 |
| IRC, 99.9%, 1-year | 30.62 | 30.52 to 30.73 |
| Economic capital, 99.9%, 1-year | 66.57 | 66.34 to 66.77 |
| Expected loss, both books | 2.51 | exact |

| 99.9% loss | Gaussian | Student-t, 4 df | 2008-style copula | 2020-style copula |
| --- | --- | --- | --- | --- |
| EC, before EL | 69.1 | 102.1 | 123.7 | 95.3 |
| IRC | 30.6 | 41.9 | 50.3 | 41.5 |

**The choice of copula matters far more than sampling error.** Student-t raises the EC loss by 47%, while the sampling error of the Gaussian figure is about 0.2%.

**The reference run has 4 findings and no integrity failure.** On the main history the 99% VaR has 11 exceptions in 1,000 days, so Kupiec passes (p = 0.87). Three pairs of them fall on consecutive days, so conditional coverage fails (p = 0.0003 at 99% and 0.0025 at 97.5%). The last 250 days hold 6 exceptions, a yellow zone, and Z₂ is −0.80. This is the known weakness of plain historical simulation: the average is right, but it reacts too slowly when volatility jumps. A volatility-scaled version is the natural next model.

## 10. Choices you may want to change

| Choice | Alternative | What it would change |
| --- | --- | --- |
| Overlapping 10-day shocks | 1-day × √10 | Simpler and backtestable, but assumes a linear book. VaR falls by about 8% here |
| VaR rank with n + 1 | ⌈nα⌉ | More common, but expects 1.2% exceptions at 99% |
| Losses valued at today's market for EC | Revalue at 1 year with forward curves | Adds a year of carry and lowers EC |
| Gaussian copula as the base | Student-t as the base | EC up by about 50% |
| One 3-month liquidity horizon | Longer for weaker or concentrated names, as the IRC guidelines expect | Fewer resets for those positions |
| Issuer-level offset of bonds and CDS | Separate them and model basis risk | The IRC would rise. The guidelines allow netting only in the same instrument. Here the losses are valued separately but share one default and one recovery draw |
| Authored concentration in two banking names | Even sizes | EC falls and the importance sampling gain changes |
| European options only | Add American exercise | Needs a tree or a PDE, and new golden files |

## 11. What was checked, and what was not

A throwaway Python model of sections 2 to 7 produced the reference results and tested the formulas. It is not part of the repository.

- **Pricing:** bonds and CDS match numerical integration to 2e-16 per unit notional.
- **Greeks:** every analytic value matches its bumped value within the limits in section 7.
- **Random numbers:** the Philox code matches NumPy's separate implementation.
- **Synthetic data:** a second program, written from section 2 and generator.json alone, rebuilt both 1,511-row histories byte for byte.
- **Credit:** naive and importance sampling agree within 1 combined SE. Mean loss matches the closed form in both measures and in both stress scenarios. The benchmark gap falls from 7.7% to 1.9% to 0.5% as obligors grow from 75 to 300 to 1,200, in line with a 1/n rule.
- **P&L explain:** the residual's standard deviation is 1.9% of the P&L's over 250 days.
- **Files:** all inputs pass their schemas and the semantic rules, and deliberately broken inputs are rejected.
- **A second credit program:** a separate throwaway C++ program, written from this text, reproduced the prices of all 48 bonds and CDS to 2e-15 and the base EC and IRC results, naive and importance sampled, to better than 1e-11 relative. It also exposed the solver problem described in section 5, which the text now rules out.
- **Makefile:** the dependency graph ran end to end with stand-in tools.

**Not checked when this contract was frozen, and what has happened since**

- **The other golden numbers came from one model.** That covers VaR, backtests, P&L explain, stress and convergence. Since then the C++ engine has reproduced its 14 files within tolerance, and Track B's Python rebuild all 15 (`engine/README.md`, `docs/figures/data/replication.json`). All of them still follow this one text, so an error in it would appear in each.
- **No part of the repository's code had been written.** It now exists and passes its own tests. The measured run time is in `docs/benchmarks.json`.
- **The US final rule** was read about in summaries, not in the rule text. Check that text before quoting it in the report.

## Sources

- Federal Reserve, [SR 26-2](https://www.federalreserve.gov/supervisionreg/srletters/SR2602.htm) and [its attachment](https://www.federalreserve.gov/supervisionreg/srletters/SR2602.pdf), which replaced SR 11-7.
- Basel Committee, [MAR32](https://www.sif.admin.ch/dam/sif/de/dokumente/basel-3/MAR32.pdf.download.pdf/MAR32.pdf), for multipliers and the P&L attribution zones, and [MAR33](https://www.bis.org/committees/bcbs/basel-framework/81304/chapter.pdf), for the default risk charge.
- Basel Committee, [Guidelines for computing capital for incremental risk](https://www.bis.org/publications/200907-standards-guidelines-computing-capital-incremental-risk-trading-book.pdf), 2009.
- [12 CFR 217.204](https://www.law.cornell.edu/cfr/text/12/217.204), for the current US VaR multipliers.
- PwC, [Basel III endgame and Fed thresholds](https://www.pwc.com/us/en/industries/financial-services/library/our-take/basel-iii-endgame-fed-thresholds-dec-18-2026.html), December 2026, for the US final rule.
- Glasserman, [working paper with the two-step importance sampling method](https://www.fdic.gov/system/files/2024-07/2005-01.pdf), after Glasserman and Li (2005).
- Acerbi and Szekely, [Backtesting expected shortfall](https://www.msci.com/documents/10199/22aa9922-f874-4060-b77a-0f0e267a489b), 2014, for Z₂ and its critical value.
