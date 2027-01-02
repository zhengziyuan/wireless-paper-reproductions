# How much can unresolved local steps still change?

[Service floors](../minimum/README.md) · [Finite apertures](../apertures/README.md) · [The alternating continuations](../continuation/README.md) · [Additional solver](refine_controls.py) · [Independent check](check_extra.m)

The three linked studies keep all returns at their specified budgets, including unsuccessful stopping tests. This diagnostic takes **every** such return, using the same channel, angles and power shares, and spends at most 40 additional joint iterations. It never substitutes an improved value into the original mean.

For a stream with a positive rate floor, allocate surplus power after meeting all minimum requirements, exactly as in [the base formulation](../minimum/README.md). The other two experiments have zero minimum on the hotspot streams. For all three, use the true sum rate under the 100 W and +3 dB protection requirements.

The [local solver](../channel_finish.py) builds central differences of the **analytic gradient** on the current simplex face and all 25 angle coordinates. It shifts eigenvalues of the local negative Hessian away from zero and proposes a bounded Newton step. A projected gradient step can release a share at zero. The two proposals use line search. An absolute drop up to $10^{-10}$ bit/s/Hz is permitted on a trial only when the measured stationarity residual falls by more than 20 percent. The final sum is compared with the initial value with a $10^{-8}$ tolerance. The underlying nonconvex problem can have distinct local solutions.

## Results

| Study | Returned states revisited | Satisfied the original test after one more step | Largest additional rate (bit/s/Hz) |
|---|---:|---:|---:|
| [Minimum rates](minimum-00.csv) | 60 | 60 | $5.38\times10^{-11}$ |
| Finite apertures | 0 | 0 | No missed tests |
| [Continued optimization](continuation-00.csv) | 19 | 19 | $1.44\times10^{-10}$ |

The largest final residual over these 79 returns is below $5.87\times10^{-9}$. [MATLAB](native.json) independently checked the physical states. This is evidence about the cost of finishing these specific local steps. It says little about the gain from a different initialization.

## Evidence

The CSV rows record figures of merit before and after the extra search, the original and final two residuals, the number of extra iterations, power, protected margin, weakest rate and the entire vector of final shares, angles and prices. The first four columns identify an input.

| Source | Setting | Method | Draw |
|---|---|---|---|
| 0 | Indices 0–3 for 0.25, 0.5, 1 and 1.5 bit/s/Hz | 0 for the constrained solve | 0–999 |
| 1 | Levels 1–7, in steps of 4,000 elements per panel | 0–3 for flat, focus, flat-independent, focus-independent | 0–999 |
| 2 | Physical series indices 0–34 | 0 for continued alternation, 1 for switching to joint steps | 0–999 |

The stopping test requires both the share simplex gap and the angle-gradient norm below or equal to $10^{-5}$. A solver limit or line-search exit remains visible even if the attainable change in rate is small. Powers are in W, rates are in bit/s/Hz and angles are in radians.

Run `python -B refine_controls.py` to reconstruct initial and final rates, feasibility and both first-order diagnostics. `python -B refine_controls.py --output new-run` generates the extra states from the original returns. Restrict the calculation with `--study minimum`, `--study apertures` or `--study continuation`. A branch without misses generates no CSV file. Run `check_extra` in MATLAB to reconstruct the transmitted beams, rates and margins and check the surplus shares from prices and physical SINR.
