# When two paths vanish at the initial angles

[Indexed configurations](summary.json) · [Fixed beam designs](../fixed/README.md) · [Physical bounds](../curves/README.md) · [Path generator](../curves/banks.py)

**在基站角度锁定时，若初始反射链路的每条路径都被至少一端挡住，论文算法会停在原角度。** 这里检查哪些场景可以沿用已有的波束迭代。这个结论依赖零初始角度和前半空间方向图。换一个起点可能打开反射链路。

## Why the same trajectory works

At angle zero the normal to each panel is $e_z$. A path is active only if both the departure and arrival directions have positive $z$ components. For a strictly negative component, the response is identically zero on an open neighborhood. Its rotation derivatives vanish, including for exponent zero. Each blocked pair therefore contributes zero to the bridge matrix $B$ and every angular derivative of $B$. The missing side can differ across the two paths.

When both paths are blocked, the initial effective field $h+B\operatorname{diag}(\theta)g$ is exactly $h$. The initialization, optimal pattern amplitude, beam subproblems and all W stopping tests match the stored [direct-link computation](../fixed/METHOD.md). For any current W and amplitude the phase gradient vanishes. The RIS-rotation gradient vanishes as well, since it uses $B$ or a derivative of $B$. Both blocks stop on their first gradient check. With the BS fixed, the same argument applies to every outer iteration by induction. A W iteration cap or a missing earlier history still carries over.

With a free BS the derivative of the direct field can be nonzero even at this state. In that case these records do not justify transferring the fixed design. For schemes with no RIS the transfer requires just the fixed BS. The result concerns the stated local solver. A different initialization or a global search could move across a visibility boundary.

## Coverage

Of the 2,000 fixed BS cases, **1,127** have no active path through both panels at the initial orientation. The minimum absolute direction cosine exceeds 0.000419. All matrix summaries from Python and MATLAB agree within 7.29 × 10⁻¹² after scaling each difference by the larger of one and the absolute Python reference. The largest scaled terminal error is below 6.01 × 10⁻¹³. These checks link 2,254 reflecting-surface configurations to existing trajectories on the first four axes.

| Sweep | Previously computed direct endpoints used | Scheme and channel slots linked | Of these, all stopping flags | Original request |
|---|---:|---:|---:|---:|
| Power, exponent 0 | 500 | 1,060 | 1,053 | 3,000 |
| Power, exponent 2 | 500 | 1,060 | 1,006 | 3,000 |
| BS elements | 500 | 1,078 | 1,031 | 3,000 |
| Users | 500 | 1,056 | 932 | 3,000 |
| Rotation widths | 100 | 14,628 | 14,283 | 33,000 |
| Trade-off weight of 10 | 100 | 212 | 207 | 22,200 across all weights |

The counts are per language. The last row covers just the common 30 dBm baseline. [The full 37-weight comparison](../weights/README.md) includes this row and extends the total to 7,844 slots per language. Each language meets all stopping tests on 7,745 of those slots. For the last two rows the same 100 endpoints also appear in the second row. Every rotation setting retains its own original six scheme slots. When the BS half-width is zero, the BS cannot move even in a scheme labelled rotatable. The large number of equivalent slots adds no statistical precision. In particular, the 14,628 linked slots trace back to only 100 channels. The table excludes other solutions from the earlier power sweep.

We can compare 70 predictions with separately stored Python results for schemes 3 and 4. The absolute errors are zero for rate and utility and below 1.12 × 10⁻¹⁶ for NMSE. All 68 comparable full-stop indicators match. The last two entries lack this comparison. The [overlap records](summary.json) give the channel within the power sweep, language, scheme, three absolute errors and the stopping decision comparison.

## Verification and reuse

The [Python check](visibility.py) restores both complex path coefficients and calls the original channel and gradient code. The [MATLAB check](link_gates.m) uses independent derivatives at angle zero, differentiating element positions about the panel center. For the bridge and each of six partial derivatives the files store the Frobenius norm and the real and imaginary parts of the entry sum. The array sizes, directions and complex gains come from the same numerical inputs. Every projected phase and free rotation component tested at the blocked terminal states equals zero. No comparison relies on a small nonzero entry being rounded to zero.

All indices start at 0 except scheme numbers, which run from 1 to 6 in [the original ordering](../README.md). In `summary.json`, `indices` maps each setting to an endpoint page using `100 × origin + channel`. The earlier and new results can overlap. A shared slot enters the [coverage table](../../../../coverage/README.md) once.

```sh
python -B test_gates.py
python -B visibility.py
python -B visibility.py --all-fields --exchange /path/to/unused.json
```

The third command requires the original model in the repository and writes the shared inputs for a full native replay. In MATLAB, run

```matlab
input = jsondecode(fileread('/path/to/unused.json'));
replay = link_gates(input);
```

Columns 1–3 give the original endpoint index, the Boolean blockage indicator and the minimum absolute direction cosine. The seven triples start at column 4. The Python and MATLAB files cover blocks of 500 endpoints each.
