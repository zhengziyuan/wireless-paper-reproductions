# How much can 30 rounds say about the best initialization?

[Nine-target model](../ECHO_MODEL.md) · [Screening outcomes](summary.json) · [Every percentile](distribution.csv) · [Final choices](outcome.json) · [Saved controls](champions.json)

![Short and extended runs on all paired starts](distribution.svg)

The short search, the equal extension and the extra repairs are three separate comparisons. The top panels show percentiles of the initial search and the equal extension, sorted separately. Subtracting the two lines does not give an individual start's gain. The bottom panels use the original ranking to form 100 bins of 60 starts. They show the mean **paired** change within each bin. The graph uses no digitized ordinates.

## Who won and what changed?

| Scale | Winner after 30 rounds | Same start, extended | Best of extended block leaders | Best of all extended | Original rank of final choice |
|---|---:|---:|---:|---:|---:|
| Single PRI | 17.94522 | 18.05663 | 18.08847 | 18.08847 | 4 |
| Recovered coefficients | 36.31542 | 36.92052 | 36.92052 | 37.06166 | 317 |

All four score columns use the minimum over the nine target SINRs in dB. The phase selected for the first row comes from trial 2993. On the second row, extending only block leaders would miss trial 237. The winners changed in 63 and 100 of the 188 blocks, respectively. The average paired improvement over the same starts was 0.41487 and 0.69828 dB, with sample standard errors 0.02430 and 0.00306 dB.

After the common budget the single-PRI test passed 5,975 of 6,000 times and the recovered model passed 6,000 times. The extra pass used 641 steps across the outstanding 25 single-PRI endpoints. All passed afterward. Neither best score changed. The original screening, equal extension, and conditional follow-up records remain separate.

## What was held fixed

At 1 W, nine target directions share 400 fixed-layer phases and 256 sliding-layer phases. Each target may use one of 25 legal offsets. If $a_{ij}$ is the complex field at direction $i$ and position $j$, its echo is $v_{ij}=\eta |a_{ij}|^4$. For fixed phases we evaluate every offset and choose the highest ratio for each target. The denominator always includes all eight other echoes at that same offset. The score in the JSON records is

$$
s = \min_i \max_j \left(\log v_{ij} - \log\left(1+\sum_{k\ne i}v_{kj}\right)\right).
$$

Multiply by $10/\log(10)$ for dB. The two models use the same 6,000 initial phase vectors. `single` uses the provisional single-pulse interpretation at −73.88 dB/W. `archive` uses the recovered coefficient $(0.04\cdot0.0016)^2/0.001$. The two problems are optimized independently. Replacing one by a vertical shift of the other would also move interference incorrectly.

## Controlled budgets and selection

1. [The short search](../ensemble.py) uses 30 outer rounds with up to eight inner steps. It saves each start's initial, last and best feasible scores. [The repeat check](refine_all.py) regenerates the same pseudorandom streams and checks the three scores and the best step index before extending any state. The search uses the actual best worst-target score reached on that trajectory.
2. We split the bank into 187 groups of 32 and one of 16 for storage. Each of the 188 original group winners per law was already extended. We reuse its exact result and give all other starts the same opportunity, without selecting on the outcome. [The limited-memory solver](../second_pass.py) uses up to 900 updates. It builds phase directions from the active target gradients, rebalances ties, and checks the full choice of offsets after a trial step. If necessary [the curvature solver](../curved.py) gets up to 80 more updates with the analytic Hessian. We retain every result, misses included.
3. `summary.json` compares extending the old overall winner, extending the 188 old group winners, and extending all 6,000. `changed` counts groups whose winning ID changed. `prior_rank` counts starts that were better before the extension by more than $10^{-8}$ dB, plus one. `se` describes variation of the mean paired gain across initializations of this single scene. It says nothing about variability over new scenes or the uncertainty of the maximum.
4. [The separate repair](terminal.py) gives only failed endpoints up to 400 curvature steps, 900 limited-memory steps, then 400 curvature steps, stopping after a successful check. It records the sequence in [extra.json](extra.json). [The final comparison](champions.json) selects the highest feasible score after these additional operations. The preceding graph and table remain unchanged. The user count, powers and scoring equations never depend on whether a run passed.

## What is checked

For the currently maximizing offset of each target, let $f$ list the log ratios and $J$ their Jacobian with respect to all 656 angles. The pass conditions use nonnegative weights $w$ summing to one, $\|J^T w\|_2\le10^{-5}$ and $w^T(f-\min_i f_i)\le10^{-6}$. This is a first-order test on a selected schedule. At ties between offsets a different schedule could have another improving direction. No global optimum is claimed.

The [block tables](results/) retain ordered scores, original winner flags, evaluation counts, residuals, chosen offsets and target weights. `KEYS` in [refine_all.py](refine_all.py) defines the row order. Trial IDs and offsets start at zero. Terminal phase arrays accompany every block winner and every miss. Additional repair phases are retained separately. Every state in the equal extension was also checked by MATLAB using full-precision transfers before the compact results were assembled.

## Reproduce

From this directory, the first command regenerates one block, including all phases for both models. A full independent run selects blocks 0 through 187 by changing the exclusive upper limit to 188 and using a fresh directory. The next two commands verify the distributed tables, rankings, plotted data, stored phases and final choices.

```text
python -B refine_all.py new-run --first 0 --last 1 --mat
python -B selection.py
python -B terminal.py
```

To re-solve the exceptions in one block, run `python -B terminal.py --block 0 1`. For the independent MATLAB implementation, `check_all` checks every stop flag and reconstructs all saved winner and repair witnesses. To verify every reconstructed phase vector in a regenerated block run `check_all({'new-run/block-000.mat'})`. The same function takes a cell array of file names for a larger interval. Each call checks the score, offset choice, weighted gradient and complementary slack using an independently built steering and placement matrix.
