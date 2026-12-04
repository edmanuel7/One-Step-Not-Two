# One step, not two: a worked example

A short R example to accompany Lloyd and Manuel, "One Step, Not Two: Estimating Dynamic Causal Effects in Macroeconomics with Control Variables".

It estimates the effects of monetary policy using the Romer and Romer (2004) identification in two ways:

- **Two-step (current practice).** Regress the change in the intended federal funds rate on the Greenbook forecasts, keep the residual as a "shock", then run a local projection of the outcome on the shock.
- **One-step.** Run a single local projection of the outcome on the change in the intended funds rate, with the Greenbook forecasts included as controls.

The paper shows that the two-step either reports wider standard errors than the one-step (when the shock is unrelated to the other controls in the local projection) or suffers from omitted-variable bias (when it is not). This example shows both cases in a few lines of code.

It also serves as an example of different ways to handle mixed-frequency data in local projections: the policy variable is observed at FOMC meetings while the outcomes are monthly, and the script estimates the same responses at meeting frequency and at monthly frequency.

## What is here

| File | Contents |
|---|---|
| `one_step_vs_two_step.R` | The example. About 150 lines, commented. |
| `data/RomerRomer2004_controls.xlsx` | The change in the intended funds rate and the 18 Romer–Romer controls, at FOMC-meeting and monthly frequency, March 1969 to December 2007. Its `README` sheet defines every variable. |
| `data/macro_monthly.csv` | Industrial production, consumer prices, the unemployment rate and the federal funds rate (FRED series `INDPRO`, `CPIAUCSL`, `UNRATE`, `FEDFUNDS`). |
| `output/` | What the script writes: the two figures below and every coefficient in `lp_results.csv`. |

## Running it

You need R with the packages `readxl`, `sandwich` and `ggplot2`. From this folder:

```bash
Rscript one_step_vs_two_step.R
```

## What it does

The policy variable is observed at FOMC meetings and the outcomes are monthly, so the example also shows two ways to handle mixed-frequency data in one step.

**A. Meeting frequency.** One observation per FOMC meeting. The outcome is dated by the month of the meeting and moves forward month by month. The one-step regresses it on the change in the intended funds rate and the 18 controls.

**B. Monthly frequency.** One observation per month. The change in the intended funds rate and the controls are summed over the month's meetings and are zero in months without a meeting. The one-step adds an indicator for months with a meeting (`D`) and the number of meetings (`N`), which are needed because the controls are zero elsewhere. The two-step follows current practice: the meeting-level shocks are summed within the month.

Each is run without and with auxiliary controls: six lags of the monthly changes in the four macro variables, the kind of controls a researcher would normally add. Horizons run to 48 months and standard errors are heteroskedasticity-robust.

## What you should see

**Without auxiliary controls** the two approaches give the same impulse responses, but the two-step's standard errors are 1.6 to 2.6 times wider.

- At meeting frequency the coefficients are identical.
- At monthly frequency they differ slightly (at most 0.26 two-step standard errors), because summing meeting-level shocks is not the same as running the first stage on monthly data. With the first stage run on the monthly data, they are identical again.

**With lagged macro controls** the two approaches give different impulse responses. The shock is predictable by the lags, and partialling them out leaves it correlated with the Greenbook controls again. The gap reaches about 2 two-step standard errors at meeting frequency (for unemployment) and about 1.5 at monthly frequency, and the two-step's standard errors are still wider.

![Meeting-frequency local projections](output/irf_meeting.png)

![Monthly local projections](output/irf_monthly.png)

Top row: no auxiliary controls. Bottom row: with lagged macro controls. Bands are 90 percent.

## Data sources

The Greenbook data are from the replication files of Wieland and Yang (2020), who extend the original Romer and Romer (2004) dataset to 2007. The regression of the policy change on the 18 controls in the spreadsheet reproduces their published shock series. The macro series are from FRED, downloaded in October 2026. Please cite Romer and Romer (2004) and Wieland and Yang (2020) when using the Greenbook data.

## References

- Romer, C. D. and D. H. Romer (2004). A New Measure of Monetary Shocks: Derivation and Implications. *American Economic Review* 94(4), 1055–1084.
- Wieland, J. F. and M.-J. Yang (2020). Financial Dampening. *Journal of Money, Credit and Banking* 52(1), 79–113.
