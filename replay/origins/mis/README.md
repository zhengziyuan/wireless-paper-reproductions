# Two sliding metasurface studies

[通信图 7–11](LINKS.md) · [感知图 2–16](ECHO.md) · [通信推导](communication-theory/README.md) · [感知推导](sensing-theory/README.md) · [Cold starts](regenerate/README.md) · [Shared geometry](MODEL.md) · [Gallery](../../coverage/GALLERY.md) · [Implementation notes in Chinese](../../CORRECTIONS.zh.md)

The two layers keep a common set of phases. The second layer slides over part of the first. The [geometry](aperture.py) is the same in both studies. The payoffs differ. A communication user receives the scheduled power. An echo traverses the surface twice and competes with returns from other directions.

| Question | Communication | Sensing |
|---|---|---|
| What is optimized? | Minimum SNR, reported in linear units | Minimum echo SINR in dB, with a separate peak sidelobe experiment |
| Source conventions | [Steering orientation, amplitude and smoothing](LINK_MODEL.md) | [Pitch, echo powers, nuisance signals and two noise conventions](ECHO_MODEL.md) |
| First numerical study | [859 configurations and 71 controls](comm_grid.py) | [150 distinct configurations under two gains](sense_grid.py) |
| New selection | [Each user can choose any legal shift](main_communication.py) | [Each target can choose any legal shift](main_sensing.py) |
| Independent checks | [MATLAB solver and stationary upper bounds](independent/README.md) | [MATLAB fields](check_echo.m), [continuous sector extrema](off_grid.py) |
| Budget controls | [Probability optimization](PROBABILITY.md), [earlier study](../../strict/validation/mis-communications-20261229/README.md) | [Grouped 6,000-start study](ensemble.py), [earlier outer loops](../../strict/validation/mis-sensing-fig3-20261229/README.md) |

## Run a case

Use the [replay environment](../../requirements.txt) and run these commands inside this directory. No historical MATLAB workspace is needed. For a single-thread comparison set the number of BLAS threads to one before launching Python.

~~~sh
python -B test_aperture.py
python -B comm_grid.py --code 1x64-1x36-2
python -B sense_grid.py --case 0
~~~

The second command uses a 64-cell first layer, a 36-cell moving layer, two receivers and all 29 offsets. The third calculates a two-way echo under both gain conventions. In either case, append `--output trial.json` to write a fresh result to a new path. A new run can choose a different local solution. The channel, feasible set, sampling budget and test of the returned state are part of the comparison.

## What to verify

1. Test steering and placement against explicit multiplication of the two layers. A transposed aperture and a different flattening order have different consequences.
2. For any proposed phases, enumerate the offsets again. Compute actual receiver strengths and, where applicable, all interfering returns.
3. Test local stationarity at the chosen discrete positions. The multipliers for the active directions should be nonnegative, sum to one and produce a small weighted gradient. This test does not guarantee global optimality.
4. Compare only scores measured on the same input. Changing hardware, user counts, beam constraints, power or echo normalization requires new evaluations.

The primary figures start from the models and the recorded numerical states. New plots and CSV tables can be regenerated using [redraw.py](../../RUN.md). Separate historical review tables use old graphic readings solely to quantify differences. The [source measurements](source-facts.json) are numerical summaries without the original documents or script bodies.
