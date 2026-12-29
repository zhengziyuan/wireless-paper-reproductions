# Recompute an instantaneous-CSI example

The [replay guide](../../../README.md) lists the dependencies for all offline checks. Run these commands in this directory.

```sh
python -B chapter_summary.py
python -B native_summary.py
python -B test_chapter.py
python -B test_native.py
python -B test_bounds.py
python -B bound_summary.py --rebuild
```

Each test recomputes the quantities available from compact observations. The reconstruction of the ceilings uses all 1,000 PCG64 states at each of two satellite factors. [BOUNDS.md](BOUNDS.md) includes the independent MATLAB exchange. The three figure scripts are `figures.py`, `native_figure.py` and `draw_bound.py`. All are included in [verify.py](../../../verify.py).

## Shared states

Choose a fresh output path. Python constructs the original random inputs from stored state vectors and checks the two selected examples before writing the file.

```sh
python -B chapter_example.py --mat chapter-tests.mat
```

In MATLAB, from this directory, run

```matlab
signals = check_chapter('chapter-tests.mat')
z = load('chapter-tests.mat','lift12')
[dualGap, score, signalError, projectionError] = chapter_lift(z.lift12)
```

This example covers twelve terminal states and two gradients. The exchange also contains the lifted phase step of the interrupted example. The separate phase check in [chapter_lift.m](chapter_lift.m) verifies the full Hermitian primal matrix, its bound and the rounded solution.

## Fresh optimization

Use the complete checkout, Python 3.12, NumPy, SciPy, CVXPY and Clarabel. For the historical recovery path, SCS is also available as a backend. Run in this directory.

```sh
python -B chapter_example.py --compute
python -B run_one.py 354
```

The first command resumes the recorded failed update at index 12 and solves a complete example at index 353. The second selects one zero-based index between 0 and 999. It regenerates the channel and randomization stream and runs the direct numerical solver. It checks the resulting cursor and reports all original stopping decisions and six new rates next to the retained rates. Earlier CVX-based results can differ from a fresh solve. The commands leave the evidence files unchanged.

For an independent native experiment use MATLAB R2022b from this directory. No external optimizer is required for these two examples.

```matlab
first = native_example(0);
later = native_example(49);
```

The argument may be any integer between 0 and 999. The function restores a recorded generator boundary, consumes only the required intervening channel samples and Gaussian draws, solves the selected realization and prints differences. It restores the caller's generator and search path on exit. For more than one realization, [chapter_native.m](chapter_native.m) accepts a configuration and the index of the current channel. Seed the generator only at the start of a sequence. The index labels the output and does not seek on its own.

## What to compare

[The data dictionary](EVIDENCE.md) gives the element order in each array. The MATLAB and Python samples with the same index have different random inputs. Use the shared-state example to compare parameter-level calculations. Use the two full banks for comparisons of distributions and aggregate stopping behavior. The [method notes](SOLVERS.md) describe the role and numerical scope of the upper bounds.
