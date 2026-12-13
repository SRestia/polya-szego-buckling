# Verification notes

The statement under review is Theorem 1.1 in [paper.pdf](paper.pdf). The target is the sharp volume comparison in every integer dimension starting at 2, with test space given by closure of compactly supported smooth functions. A sign assumption on the first mode would change that target.

## Dependencies

* Section 2 reconstructs the scalar flux and energy from the chosen rational function. All uses of radial positivity there depend on Proposition 5.1.
* Section 3 uses the Hessian calibration of [Dai, Sun and Zhang, Section 2](https://arxiv.org/abs/2611.15243v2) with variable scalar coefficients. The proof includes both endpoints, the critical set and the nodal interface. The local symbolic check verifies seven identities including the center slope.
* Section 4 applies [Van Schaftingen's approximation by polarizations](https://arxiv.org/abs/0902.0637). The variable assigning each point its upper supporting quadratic may be arbitrary. Only the lower envelope is rearranged. The ball calculation uses the actual distance from the center.
* Section 5 uses the [Bessel product and zero formulas](https://dlmf.nist.gov/10.21), a trial function on the ball in dimension $n+2$, and two exact coefficient certificates. No finite cutoff in dimension or in the Bessel product enters the proof.

## Recorded exact checks

| Script | Case | Multidegree | Positive terms | Positive monomial |
| --- | --- | --- | ---: | --- |
| buck_monotone.py | Lower | 11, 10, 2 | 214 | $q^2$ |
| buck_monotone.py | Upper | 11, 10, 2 | 217 | $q^2$ |
| buck_determinant.py | U | 12, 42, 8, 4 | 17275 | $z^3$ |
| buck_determinant.py | I below 1/16 | 12, 42, 8, 4 | 24570 | $z$ |
| buck_determinant.py | I from 1/16 | 12, 44, 8, 4 | 19120 | $1$ |
| buck_determinant.py | O | 14, 56, 12, 6 | 70798 | $z^5$ |

The variable order is $(q,z,t)$ for monotonicity and $(N,z,t,v)$ for the determinant. The symbol `y` in the determinant code represents the auxiliary parameter $\eta$ before the final substitution and $z$ afterwards. The split $q=n/8$ belongs to I. Only the parameter substitutions use enlarged ranges.

## Scope of review

Independent AI review passes checked the statement, the signs of the radial derivatives, completion of squares, the nonlinear comparison and the parameter coverage. In an early draft one denominator clearing treated a numerator of $\mathcal Y\mathcal Z$ as if it represented $\mathcal Y$. That computation was discarded. The included code stores the product as `YZ` and the proof gives the positive factor used to clear the denominator.

The paper and scripts use the shift $n+12$ throughout. Trials with the unshifted parameter do not establish the claimed range. These checks are intended to aid independent review. They do not certify the analytic arguments by machine.
