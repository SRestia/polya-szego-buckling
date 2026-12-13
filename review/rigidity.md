# Adversarial review of the equality proof in version 3

**Internal AI review by a separate GPT agent, 14 December 2026.** This review concerns Section 6 of *The first clamped buckling load in every dimension* and the results used there from Sections 1–5. It carries no claim of external peer review, formal verification or priority.

**Finding.** I found no blocking defect in the classification or the simplicity claim for $n\ge2$. The argument needs two distinct facts from the comparison proof. One is the nonnegative integrated energy for the assigned parameter. The other is **strict** positivity of the local Hessian form at every interior parameter. The latter would not follow just from the inequality for the Rayleigh quotient. I checked its source in the sign estimates and replayed the exact calculations listed below.

## 1. Can the denominator escape on an unbounded open set?

At volume $|B_k|$, equality gives infimum one. Any separation into two nonempty open pieces gives a fixed strict gap on both pieces by the volume bound. A compact test splits because its support meets each relatively closed piece in a compact set inside that piece. Density transfers the gap to the full space. This argument also covers infinitely many components by grouping them into two sets.

For zero extensions with unit gradient norm, Plancherel bounds the full Hessian by the Laplacian norm with equality. The Fourier estimate for the low frequencies uses only the finite measure of the support up to null sets. Its coefficient $(2\pi)^{-n}|B_\epsilon||\Omega|$ can be absorbed using one fixed radius. There is no free constant in the global space, since a zero gradient on all of $\mathbb R^n$ forces an $L^2$ function to vanish.

The gradients vanish almost everywhere outside $\Omega$ by approximation, even when its boundary has positive measure. One may use $q=4$ in dimension two and $q=2n/(n-2)$ in higher dimensions. The uniform $L^q$ estimate for the gradients then makes their squared $L^2$ tails at most $C|\Omega\setminus B_M|^{1-2/q}$. Rellich on ambient balls and a diagonal subsequence therefore preserve the full denominator. The weak limit belongs to the closed zero-extension space. This excludes loss of gradient mass without a boundary hypothesis.

## 2. Does the comparison control every Hessian direction?

I checked the identity in Section 3 with the signs of both divergence corrections retained. Put $\alpha=\xi-AP$ and $\beta=\tau-mCP$. The coupled part is $a\alpha^2+d\alpha\beta+E\beta^2$. Its Schur complement is

$$
a-\frac{d^2}{4E}
=1-\frac{Z}{y}\left(\frac{1-sy}{1-sA}\right)^2-\frac{d^2}{4E}.
$$

Section 5 establishes its strict positivity for $0<r<k$. The sign in $d=2G+jDG$ follows from $s'=sA-1$. Since $E>0$, this also gives $a>0$. The mixed coefficient $1+a-d$ is at least $1/3$ by $G_s>0$ and $G\le1/3$. The traceless coefficient is at least $2/3$. For $n=2$ the tangential block consists solely of its trace, which is already controlled by the coupled part.

I checked the passage to the determinant polynomial. The quantities $\mathcal Y\mathcal Z$ and $E$ are positive. The determinant as a function of $j$ is concave, so each pair of endpoint bounds from the integral ratio lemma suffices. The upper bound follows by weighting the ordered $M_i$ with $b_i/W$. For the inner bound the denominator of the comparison map at $(n-W)/r^2$ is $(n+W+Q)/r^2>0$. For the outer bound $M_i\le M_1$ and $T/q<4$ give the range required for the exponential comparison. Strict tail bounds ensure that the two rational auxiliary parameters can be finite. The split includes $q=n/8$ in the inner case and $\eta=1/16$ in the second inner chart.

I replayed **verify_local.py**, **buck_monotone_integer.py** and **verify_rigidity.py** with assertions enabled. The last also runs **buck_determinant.py**. The two monotonicity polynomials had 214 and 217 terms. The determinant replay gave the following positive witnesses, using the final variables of Section 5.

| Chart | Positive terms | Witness |
| --- | ---: | --- |
| Upper | 17,275 | $z^3$ |
| Inner, $\eta<1/16$ | 24,570 | $z$ |
| Inner, $\eta\ge1/16$ | 19,120 | $1$ |
| Outer | 70,798 | $z^5$ |

The constant witness covers the chart where $z$ can vanish. The other charts require $z>0$. The alternative fixed-dimension checks also passed in dimensions 2, 3, 4, 47 and 48. These replays check exact algebra and use the manuscript's analytic reductions.

## 3. Can an additive constant or harmonic term survive?

Variation yields $\Delta^2U=-\Delta U$ on $\Omega$. This equation alone allows an arbitrary harmonic summand. The proof uses it first for interior analyticity. The lift $e^t\Delta U$ is harmonic on the product, and testing in space before evaluating at $t=0$ legitimizes the slice. Subtracting the analytic representative of $\Delta U$ from that of $U+\Delta U$ recovers $U$.

A regular patch with $U,P>0$ after a sign choice exists by the gradient normalization and interior smoothness. The patched tests agree there exactly and converge globally in $H^2$. For each test the compact fluxes integrate to zero and the transformed function has admissible support measure. The scalar comparison applies even with the endpoint assignments. Thus the integral of the fixed patch defect is bounded above by a quantity tending to zero. This requires no limiting argument for nonlinear functions of the minimizer at critical or nodal points.

On the patch the vanishing defect gives $De=-\Pi/\rho$ and $\nabla P=PAe$. The identity $s(\rho)=U/P$ gives $\nabla\rho=-e$, so $x+\rho e$ is constant. Crucially, the same identity uses the value of $U$ and gives $\nabla\log U=\nabla\log u(\rho)$. It determines a multiple of the full profile $X+c$ with its prescribed shift. No additional constant or harmonic summand remains. Analytic continuation uses the uncut Bessel series in squared radius and connectedness of $\Omega$.

## 4. Could a non-ball or a positive-capacity slit attain equality?

Inside the recovered ball $B$ the profile is strictly positive. Division of the zero extension by the profile times its amplitude is locally Sobolev there, even though division near the sphere need not be bounded globally. The quotient is almost everywhere an indicator. Differentiating its idempotence is valid by boundedness and forces zero gradient. It equals one on the patch, hence almost everywhere on the connected ball. Equal volume then excludes exterior points by openness, including points on the sphere. This proves actual containment. The ball is unique up to equality of open balls, so every real minimizer yields the same profile up to scale. Splitting the nonnegative quadratic defect into real and imaginary parts gives complex simplicity.

To rule out positive-capacity slits one needs equality of the clamped spaces. Multiplication by $\psi/(\lambda w)$ is bounded in $H^2$ for a fixed compact test $\psi$ in $B$, since its support avoids the sphere. Applying it to the smooth approximants gives the required density. The exterior cone argument for Lipschitz domains uses the usual one-sided definition.

## 5. Capacity and noncompact holes

The smooth truncation estimate handles the second derivative term. For the positive majorant $v$, integration of the indicated divergence bounds $\||\nabla v|^2/(1+v)\|_2$ by $(2+\sqrt n)\|D^2v\|_2$. On the support of $\theta''(v)$ the denominator is at most two. This yields nonnegative exact cutoffs of arbitrarily small norm without a dimension-dependent Sobolev product assumption.

Relative closedness suffices for the compact exhaustion. For the forward implication, finite sums of nonnegative exact cutoffs cover each compact subset of the union of their open neighborhoods with the same small norm bound. The reverse implication needs only the compact hole intersecting the support of each test. Neither argument assumes positive distance of the entire hole from the sphere.

I compared the definitions with Dai, Sun and Zhang, arXiv:2611.15243v2, Section 5.3. Their admissibility condition is pointwise for a nonnegative Bessel potential and allows infinite values. The heat resolvent has the required multiplier. For a smooth test, convolution with its signed resolvent source gives the test pointwise by continuity. Taking the absolute value of the source gives domination. Summing nonnegative densities with summable norms preserves pointwise domination by monotone convergence. Conversely, the factor two in the lower semicontinuous potential produces an open strict superlevel set. Mollification on a compact subset can use a scale depending on the density, while the multiplier cutoff and its norm bound depend only on that compact set. This proves equivalence of the null-set conditions for the holes under discussion.

The point example is consistent at the borderline. In dimension four the scaled Hessians are supported on disjoint annuli, so their average has squared norm $O(1/N)$. Below dimension four bounded point evaluation excludes every nonempty hole.

**Scope.** This review tests the added rigidity argument and its dependencies. It presupposes the comparison theorem as developed in the manuscript. I did not independently reconstruct every step of that earlier theorem or conduct a literature search.
