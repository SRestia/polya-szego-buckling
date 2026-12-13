# Verification notes

[Theorem 1.1](paper.pdf) is the sharp volume comparison on the closure of smooth compactly supported tests in every dimension starting at 2. [Theorem 6.1](rigidity.tex) gives its equality cases and first eigenspace. Both allow sign-changing tests.

## Version 3 checks

The decisive strict inequality is the last one in Proposition 5.1. Although Proposition 3.2 uses a weak determinant bound, the stronger result $a-d^2/(4E)>0$ holds on the full open radial interval. It forces both scalar Hessian errors to vanish in (9). The mixed column and traceless block have coefficients at least $1/3$ and $2/3$ respectively. No strict inequality at the clamped endpoint is required.

The [internal review of Section 6](review/rigidity.md) covers compactness for the gradient norm, localization of the defect, recovery of the center, and the passage from agreement in measure to equality of clamped spaces. The [determinant review](review/determinant.md) checks the interface with the original sign proof. The [capacity review](review/capacity.md) compares the two definitions of a removable hole. An independent Claude review (Opus 5.5) of Section 6 then rechecked attainment, the strict local remainder, the centre, continuation, capacity and point defects, reran verify_rigidity.py (identical to RIGIDITY-REPLAY.txt), and spot-checked the strict determinant at 60 digits for n = 2, 3, 4, 5, 47, 48, 100, 1000 with its own code; verdict closed, minor points incorporated ([review/claude-review-v3.zh.md](review/claude-review-v3.zh.md)). Neither human refereeing nor formal verification is claimed.

The five original computations were repeated with assertions enabled and the same output as [REPLAY.txt](REPLAY.txt). The supplementary [verify_rigidity.py](verify_rigidity.py) checks the quadratic terms and the projection identities by exact symbolic algebra, rederives the cleared determinant expressions, and tests a different split at fixed dimensions 2, 3, 4, 47 and 48. It uses the existing FLINT implementation for comparison and homogenization. Run it from the repository root with `python -B verify_rigidity.py` and compare against [RIGIDITY-REPLAY.txt](RIGIDITY-REPLAY.txt). These computations do not establish compactness, continuation or the capacity arguments.

## Correction to the first version

An independent AI review identified a sign error in the constant term of the bound on $36M_2$ in commit `ade379f`. The correct numerator is $n^2+12n+20$. The original inference $M_2/J\le n/6$ left the argument for dimensions 2 through 4 unsupported. Rerunning the old expansion could not detect an incorrect input range.

The revised argument uses $M_2/J\le(n+10)/18$ throughout. In Section 5 the parameter is now $C_0=18(q+2)$, with denominator $(C_0+n+10)(1+t)$ in the parametrization of $\beta$. The interval is wider in dimensions 2 through 4, unchanged at 5 and narrower thereafter. The determinant certificate and integral ratio lemma use separate estimates that do not require this Jensen bound.

The SymPy script checks the first two Laurent coefficients, evaluates the trial integrals by binomial expansion and checks the passage to the parameter range before expanding. A second implementation in `buck_monotone_integer.py` uses integer polynomials with common denominators $K=2(q+2)(C_0+n+10)(1+t)$ and $F=3(n+8q+28)^4$. It clears $K^3F^2$ and divides exactly by $K(n+8q+28)^2$, giving four times the normalization in the text. The minimum nonzero coefficient is 18 in both integer expansions. In the paper normalization both $q^2$ coefficients are 49927128883200 and both $q^2t^2$ coefficients are 77249131315200.

Sections 3 and 4 now explain the sign of the derivative in the new coordinate, the cancellation of both poles at the outer endpoint, the source of convexity and the choice of polarizations.

## Dependencies

* Section 2 reconstructs the scalar flux and energy from the chosen rational function. All uses of radial positivity there depend on Proposition 5.1.
* Section 3 uses the Hessian calibration of [Dai, Sun and Zhang, Section 2](https://arxiv.org/abs/2611.15243v2) with variable scalar coefficients. The proof includes both endpoints, the critical set and the nodal interface. The local symbolic check verifies seven identities including the center slope.
* Section 4 applies [Van Schaftingen's approximation by polarizations](https://arxiv.org/abs/0902.0637). The variable assigning each point its upper supporting quadratic may be arbitrary. Only the lower envelope is rearranged. The ball calculation uses the actual distance from the center.
* Section 5 uses the [Bessel product and zero formulas](https://dlmf.nist.gov/10.21), a trial function on the ball in dimension $n+2$, and two exact coefficient certificates. No finite cutoff in dimension or in the Bessel product enters the proof.

## Standalone check in dimensions 2, 3 and 4

Run `python buck_low.py` to differentiate the scaled quotient directly in the three affected dimensions. The variable $u$ in this script stands for $U_1=DW$. Differentiation uses the Euler equation before either endpoint bound is substituted. Multiplication by $M^6$ is performed first, followed by the other factors shown in the paper. Each resulting polynomial in $(q,t)$ has 30 positive coefficients and multidegree $(11,2)$. In each row, the witness is the coefficient of $q^2t^0$ at both endpoints.

| $n$ | $M_2/J$ upper bound | Smallest positive coefficient (lower) | Smallest positive coefficient (upper) | Witness |
| --- | --- | ---: | ---: | ---: |
| 2 | 2/3 | 11190140928 | 9831186432 | 49927128883200 |
| 3 | 13/18 | 12890603520 | 11050352640 | 83300592761120 |
| 4 | 7/9 | 14948499456 | 12570329088 | 136773233541120 |

See [REPLAY.txt](REPLAY.txt) for the independent-directory run of all scripts.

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

## Scope of the earlier comparison review

Independent AI review passes examined the statement, the signs of the radial derivatives, completion of squares, the nonlinear comparison and the parameter coverage. In an early draft one denominator clearing treated a numerator of $\mathcal Y\mathcal Z$ as if it represented $\mathcal Y$. That computation was discarded. The included code stores the product as `YZ` and the proof gives the positive factor used to clear the denominator.

The paper and scripts use the shift $n+12$ throughout. Trials with the unshifted parameter do not establish the claimed range. These checks are intended to aid independent review. They do not certify the analytic arguments by machine.
