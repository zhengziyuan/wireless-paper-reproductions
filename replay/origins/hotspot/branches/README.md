# Why two implementations can agree on a beam and return different beams

[Main study](../INSTANT.md) · [All settings](../transfer-comparison.csv) · [Paired histories and tests](differences.csv) · [Python states](python.json) · [MATLAB states](matlab.json)

Compare like with like. First run the optimizers separately. Then make both languages evaluate **the same phases and power shares** by recalculating protected-user prices, receive directions and transmitted beams. Finally test sensitivity to the starting angles while keeping the channel unchanged. A first-order pass concerns the local point reached by a run. The objective is nonconvex.

## Which discrepancies are included?

The two programs each generated 1,000 realizations per setting. Among 35,000 primary cases, include all 15 joint optimizations for which the two sum rates differ by more than $10^{-5}$ bit/s/Hz. For 100 alternating cycles, 1,816 exceed this tolerance, including many unfinished searches. Retain all rates in the [full tabulation](../transfer-comparison.csv), and investigate the one with a discrepancy exceeding 0.1. Among the 13 additional control settings there are no further joint discrepancies above $10^{-5}$ and no alternating discrepancies above 0.1. There are another 100 alternating discrepancies above $10^{-5}$. Thus 33,184 of 35,000 primary and 46,084 of 48,000 total alternating results agree within $10^{-5}$.

The six discrepancies above 0.1 are shown here. In the column headed “First” the sum-rate paths first separate by more than $10^{-5}$ at the indicated outer cycle. Identifiers for draws start at zero. The last column gives the range over six initial phase changes, in bit/s/Hz.

| Panel and parameter | Draw | Algorithm | Python | MATLAB | First | Range at $10^{-10}$ rad |
|---|---:|---|---:|---:|---:|---:|
| 4b, 3 users | 170 | Joint | 16.826655 | 17.037191 | 68 | 16.826655 to 17.037191 |
| 4b, 4 users | 881 | Joint | 18.734936 | 19.147800 | 39 | 18.734936 to 19.147800 |
| 4b, 5 users | 240 | Joint | 21.945329 | 22.065125 | 77 | 21.945329 to 22.065125 |
| 8a, 15 dB | 565 | Joint | 31.626850 | 31.028381 | 49 | 29.672372 to 31.626850 |
| 8a, 21 dB | 999 | Joint | 21.348405 | 21.695821 | 66 | 21.695821 to 21.695821 |
| 9, 24,000 elements per cell | 951 | Alternating | 34.923662 | 35.248243 | 59 | 34.979402 to 35.380874 |

## Interpreting the test

All 15 joint endpoints in **each language** meet the two original first-order criteria. Two of the pairs also change which users have rates above $10^{-7}$ bit/s/Hz. The alternating pair misses both programs' stopping requirement at cycle 100. The [matched-budget study](../continuation/README.md) examines the effect of allowing more cycles.

Each phase perturbation uses one of the first three nonconstant discrete cosine modes over the panel ordering. Divide by its largest absolute component. Use both signs at amplitudes $10^{-10}$ and $10^{-6}$ radians. Reoptimize without changing any tap, prior share, iteration cap or physical requirement. At each scale the six joint returns span more than $10^{-5}$ bit/s/Hz in 10 of the 15 diagnostic draws and more than 0.1 in five. All 180 perturbed joint runs meet the original stopping requirement. None of the twelve alternating probes meet it by cycle 100. In the Python implementation an inner loop tests the maximum residual of a batch. The 12 perturbed runs share a new batch, while the original endpoints use the original 1,000 channels. The within-batch spread shows that tiny changes can lead to very different stationary points. This does not identify an exact floating-point operation as the cause of a particular split.

The study selected discrepant draws deliberately. Their sensitivity is **not** an estimate of frequency over all channels. The extreme return from these probes never replaces a main-figure point.

## How to check it

- `python -B branch_check.py` compares archived rates to each history and recomputes the downlink and derivative diagnostics using the archived controls. The Python score error across these 224 states was below $7\times10^{-11}$ bit/s/Hz. The signed difference in the CSV is MATLAB minus Python. The three `first` columns record the earliest cycles exceeding $10^{-8}$, $10^{-5}$ and $10^{-2}$ respectively.
- Add the parent directory to the MATLAB path and run `check_search` for the independent cross-check. This routine has no optimization loop for phases or shares. It uses its own power and beam equations. In [the 224-state check](verified.json), the largest absolute rate difference was below $3.3\times10^{-12}$, and the residual difference on the 32 original endpoints was below $5.5\times10^{-12}$.
- `python -B branch_check.py --repeat new.json` and MATLAB `result=trace_search` repeat all 9,000 searches per language in the nine affected batches. These runs reproduced their own saved objectives within $5.1\times10^{-10}$ bit/s/Hz, including rounding of the printed data. Both implementations preserve the full batch of 1,000 channels for the unperturbed replay. Python checks stopping criteria on all 192 additional perturbations. MATLAB re-evaluates their physical rate and power. Differences in libraries or processors can change the sampled trajectory. Compare final physical constraints and residuals along with rate discrepancies.
