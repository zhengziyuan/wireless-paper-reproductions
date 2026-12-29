
# Checking the statistical ordering on a finite four-antenna grid

[Implementation](ranking.py) · [Archived gain recovery](old_gain.py)

The check answers one question. On the frozen binary64 grid in Figure 19, which feasible set of four points maximizes the statistical objective? It does not order designs by the mean of 1,000 fading samples. It does not establish which objective the authors used to choose a winner.

## Objective and coverage

Each grid coordinate is treated as its exact binary64 rational value. Put an edge between distinct points at squared distance at least 1/4. Every increasing feasible quadruple has exactly one split into a first pair and a second pair. The checker also counts the same four-cliques by intersecting higher-numbered neighbors and counting remaining edges. Both totals must agree. Ties use the first lexicographic tuple. A rotation, translation or permutation is never assumed to preserve a stored finite-sample mean.

For MRT the factor for a user is one plus desired power divided by offset plus weighted squared phasor sums. For ZF it is one plus η times the determinant of the three-user covariance divided by its principal cofactor. These are the reconstruction's Equations 13 and 39. The code works with the product of three factors, since log₂ is increasing. The final evaluation of each contender uses exact fractions for the stored physical constants and for all real and imaginary parts of the phasors.

## Integer upper bounds

Let Q = 2²⁷ and B = 2¹². A scaled coordinate is rounded down after multiplication by Q. All sums in this section are integer operations. At the end, each rate factor is rounded upward on the B grid. The product of three such integers is an upper bound in units of B⁻³. Only a set with an upper bound strictly less than the exact candidate product can be discarded. This retains all ties.

* **MRT.** If the four floors sum to t, the exact Q-scaled real or imaginary component belongs to [t, t + 4]. The minimum possible absolute value is max(0, t, −t − 4). Squaring and summing gives a lower bound for the power. The normalized offset and coefficients are nonnegative. Their downward rounding preserves a lower bound for the denominator. Taking the reciprocal and rounding up gives an upper SINR.
* **ZF.** Each real matrix component changes by at most 5/Q from quantizing four terms and one possible diagonal offset. Its absolute value before and after rounding is below 2. A quadratic monomial changes by at most 2 × 2 × 5/Q. For three terms in a principal cofactor, the total is at most 60/Q. The code subtracts 64/Q. A cubic monomial changes by at most 3 × 2² × 5/Q. Expanding the real three-by-three determinant counts 15 monomials with multiplicity. Quantizing intermediate products adds at most 16/Q, including the factor two on the complex cross term. The resulting bound is 916/Q. The code adds 1,024/Q and rounds upward. All cofactor lower bounds must be strictly positive.
* **Range.** For MRT each component is at most 4Q in absolute value. Its two squared components sum to at most 32Q². Normalized coefficients lie in [0, 1]. In the ZF determinant even the sum of absolute terms, including intermediate rounding, is below 128Q². Both budgets fit signed 64-bit arithmetic. The ZF code checks ηB before multiplication and bounds the scaled determinant by 128Q. All three final factors are checked below 2²¹ before forming a product. An exceeded bound aborts the check.

The archived positive-size requirement rejected a pruned subtree with zero feasible completions. That failure remains visible. The exhaustive checker makes its own partition, independently of the producer's decisions and old cut order. It establishes the global finite-grid winner for the named model. It makes no assertion that each old pruning certificate was valid.
