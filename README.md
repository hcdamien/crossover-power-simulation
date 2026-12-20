# Crossover vs. parallel design: a power simulation

A Monte Carlo simulation in R that compares the statistical power of a two-period crossover trial with a parallel-group trial of the same size, and shows what happens to the crossover estimate when the treatment effect carries over into the control period.

All data are simulated. No participant data are used.

## Question

For a fixed number of participants, how much power does a crossover design gain over a parallel design, and how much of that gain survives carryover?

The question comes from planning a waitlist-controlled crossover pilot of a wearable device for sleep disturbance. A crossover design is attractive for a small pilot because each participant serves as their own control. Its weakness is that a device effect may persist after participants stop using it.

## Model

Each simulated participant has two measurements:

```
Y_ij = s_i + delta * treatment_ij + lambda * carryover_ij + e_ij
s_i  ~ N(0, rho)
e_ij ~ N(0, 1 - rho)
```

Total variance is 1, so `delta` is a standardized effect size and `rho` is the correlation between a participant's two measurements.

- Sequence AB receives the active condition in period 1 and the control condition in period 2. Period 2 retains a residual effect `lambda = carryover fraction x delta`.
- Sequence BA waits in period 1 and receives the active condition in period 2.

| Parameter | Values |
|---|---|
| Total participants | 20, 30, 40, 50, 60 |
| Standardized effect (`delta`) | 0, 0.3, 0.5, 0.8 |
| Within-subject correlation (`rho`) | 0.3, 0.6 |
| Carryover (fraction of `delta`) | 0, 0.25, 0.5 |
| Simulated trials per scenario | 5,000 |

## Analysis

- **Crossover:** two-sample t-test on within-subject period differences between sequences. Half the difference in means estimates the treatment effect and removes any period effect.
- **Parallel:** two-sample t-test on period 1 only, using the same participants. Carryover cannot affect it.

Both tests are two-sided at alpha = 0.05.

## Results

![Power curves](figures/power_curves.png)

Results below are for a standardized effect of 0.5.

**Without carryover, the crossover design needs far fewer participants.** It reaches 80% power at about 50 participants when the within-subject correlation is 0.3 (82% at n = 50) and at 30 participants when the correlation is 0.6 (84%). The parallel design reaches only 47% to 48% power at 60 participants.

**Carryover biases the crossover estimate toward zero by half the carryover.** With 50% carryover the estimate is too small by about 0.125, a quarter of the true effect. Power at 60 participants falls from 90% to 68% (correlation 0.3) and from 99% to 90% (correlation 0.6).

**The bias also damages the confidence interval, and more so in larger trials.** With 50% carryover, 95% interval coverage drops to 87% (correlation 0.3) and 82% (correlation 0.6) at 60 participants, because a narrower interval is centered on the wrong value.

**The crossover design kept higher power than the parallel design in every scenario simulated,** but under carryover that power comes with a biased estimate. The parallel estimate is unbiased throughout.

For a pilot, the practical reading is that the crossover advantage depends on the washout. If the washout is long enough to rule out carryover, the design is efficient. If that cannot be argued, a first-period-only analysis should be prespecified as a sensitivity analysis.

## Checks

- With `delta = 0`, the rejection rate ranged from 4.5% to 5.7% across scenarios, consistent with the nominal 5%.
- Without carryover, simulated power agreed with closed-form power from `power.t.test()` to within 0.02 in every scenario (`results/analytic_check.csv`).

## Limitations

- Outcomes are normally distributed with equal variance in both periods.
- No dropout or missing data. A participant who leaves a crossover trial after period 1 contributes nothing to the within-subject analysis.
- Carryover is modeled as a fixed fraction of the treatment effect. The simulation does not model washout length.
- The parallel comparison uses the same number of participants, not the same number of measurements.

## Reproduce

Requires R (run with 4.5.3) and `ggplot2` (4.0.3).

```
Rscript R/01_simulate.R   # writes results/power_grid.csv and results/analytic_check.csv
Rscript R/02_plot.R       # writes figures/power_curves.png
```

The seed is fixed in `R/01_simulate.R`. The full grid runs in a few seconds.

## Files

```
R/01_simulate.R              simulation and analytic check
R/02_plot.R                  figure
results/power_grid.csv       power, bias, and coverage for every scenario
results/analytic_check.csv   simulated vs. closed-form power
figures/power_curves.png     main figure
```

## Author

Hyo Chan (Damien) Park, PhD candidate, University of Washington School of Nursing
