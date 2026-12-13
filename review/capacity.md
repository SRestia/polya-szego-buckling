# Buckling equality review — space identity and capacity

Internal AI review of [rigidity.tex](../rigidity.tex) (SHA-256
DF926C7460A72D221FE08774706F02D8CAFA8807A68BA49D346B36A5B9932194)
against the local paper and the text of Dai, Sun and Zhang (DSZ)
in [arXiv:2611.15243v2](https://arxiv.org/abs/2611.15243v2), §5.3, p. 58. **Pass.**
No mathematical correction is required in the space or capacity argument.
I also checked the logic leading to the space identity, taking the
established inequality, strict signs and integrated calibration as inputs.
This review does not certify those inputs independently.

## Recovery of the space identity

* A separation of the open set into two nonempty open pieces gives two
  strictly smaller volumes. Each piece intersects the compact support of
  a test in a relatively closed, hence compact, subset of that support.
  The lower bound on each piece therefore adds to a strict lower bound
  on the whole set, also after taking the closure in the Sobolev norm.
* On a possibly unbounded set of finite volume, the Fourier estimate
  absorbs a fixed small-frequency multiple of the squared function norm.
  Plancherel controls all second derivatives. The gradients are supported
  almost everywhere on the open set by zero extension and approximation.
  The uniform higher integrability of the gradients and vanishing volume
  of the tails give tightness. Local Rellich on ambient balls suffices,
  including for $n=2$ with any fixed finite $q>2$. Thus a weak limit
  retains the unit gradient norm.
* Variation at the normalized value gives
  $\Delta^2 U=-\Delta U$, so both $U+\Delta U$ and
  $e^t\Delta U$ on their respective domains are harmonic. Pairing with
  spatial tests justifies evaluation of the second representative at zero.
  The local patch can be chosen with positive value and nonzero gradient.
  Gluing the minimizer into smooth approximants holds the local defect
  fixed. Its integral must vanish by the global bound. No convergence
  theorem for derivatives of the nonlinear transform is needed.
* The mixed term is $d\alpha\beta$, giving the stated Schur complement.
  The zero squares force the entire tangential block also for $n=2$.
  Differentiation gives $De=-\Pi/\rho$, $\nabla\rho=-e$,
  and $D(x+\rho e)=0$. The radial Bessel series continues the local
  formula analytically across the center and beyond the sphere.
* Inside the recovered ball the quotient by the positive smooth profile
  is locally Sobolev and equals the indicator almost everywhere. Its
  gradient vanishes by the bounded Sobolev product rule. Connectedness
  of the ball and the regular patch force full measure. Equal volumes
  and openness exclude even an extra point on the sphere. Uniqueness of
  a ball up to null difference gives a common profile for all minimizers.
  The same lower bound on real and imaginary parts proves complex
  simplicity. A locally Lipschitz boundary would give positive exterior
  volume at any missing interior point.
* For $\psi\in C_c^\infty(B)$, division by the profile only occurs
  on a compact subset of $B$. The smooth zero-extended multiplier
  $\psi/(\lambda w)$ acts boundedly on ambient $H^2$. Multiplying
  approximants of $U$ by it gives tests on $\Omega$ converging in
  $H^2$ to the product, which equals $\psi$ almost everywhere
  by the full-measure conclusion. No derivative trace on the hole is
  assumed. The opposite inclusion follows from containment.

## Exact cutoffs and noncompact holes

The key point is the use of a positive smooth majorant before truncation.
For $h=(1-\Delta)\phi$, a fixed nonnegative compact cutoff equal to one
on the support of $h$ times $(h^2+\varepsilon^2)^{1/2}$ gives a smooth
$F\ge |h|$ with norm at most $2\|h\|_2$ for sufficiently small
$\varepsilon$ when $h\ne0$. The resolvent $v$ is Schwartz. The
minimum principle applied to $v\pm\phi$ gives $v\ge|\phi|$ everywhere.

The divergence computation has no boundary term. Cauchy–Schwarz gives
$$
 \left\|\,|\nabla v|^2/(1+v)\right\|_2
 \le (2+\sqrt n)\|D^2v\|_2 .
$$
On the support of the second derivative of the smooth truncation in
the value variable, $1+v\le 2$. This bounds the full chain-rule term
quadratic in first derivatives. Both lower orders are controlled, and
the cutoff equals one on a neighborhood, with arbitrarily small
$H^2$ norm. This avoids a potentially invalid truncation of an
arbitrary $H^2$ test.

The compact definition agrees with its outer extension by applying one
admissible function to all compact subsets of its neighborhood. The
relative closedness of $E=B\setminus\Omega$ makes its intersection with
each compact set of a ball exhaustion compact. A compact test from the
ball equal to one near such a set, minus a close test from $\Omega$,
is admissible because the latter support has positive distance from
the compact set. For the union, the nonnegative exact cutoffs with a
summable norm budget work by finite subcovers of every compact subset
of the union of their open neighborhoods. The construction does not
attach any limit points on the sphere to the hole.

In reverse, zero capacity implies zero volume on each compact piece
by the $L^2$ term. For a fixed test on the ball the hole intersects
its support in a compact null set for capacity. Multiplying by one
minus an exact cutoff there gives a smooth test supported compactly in
$\Omega$ converging in $H^2$. This proves the full space identity.

## DSZ convention

DSZ §5.3 takes the infimum of $\|h\|_2^2$ over nonnegative densities
whose Bessel potentials are at least one on the set, allowing $+\infty$.
DSZ explicitly permits Fourier normalization changes for null sets.
The heat integral in the manuscript is the kernel of the resolvent
with angular-frequency multiplier $(1+|\xi|^2)^{-1}$. Its integral
is one by Tonelli.

1. For smooth compact $\phi$, convolution of this kernel with
   $(1-\Delta)\phi$ equals $\phi$ everywhere, since both sides are
   continuous and agree as distributions. Positivity gives the
   pointwise lower bound using the absolute value of the density.
   Summing the densities for the compact exhaustion converges in
   $L^2$ by the norm budget. Monotone convergence gives the required
   potential bound at every point of the union.
2. Conversely the doubled potential of an admissible density is lower
   semicontinuous by Fatou applied to the positive heat integral. Its
   strict superlevel set above one is open and contains the entire
   hole, including points of infinite potential. The potential is
   finite almost everywhere by Young's inequality and has $X$-norm
   $2\|h\|_2$ by the multiplier. Each compact piece has an open
   buffer in that superlevel set. A sufficiently small positive
   mollifier preserves the bound near the piece. Multiplication by a
   fixed smooth compact cutoff equal to one near the piece costs only
   a constant depending on that piece, independent of the mollifier
   scale and the density. The preceding exhaustion argument applies.

Only null-set equivalence on relatively closed holes is claimed and
proved. Equality of numerical capacity values is unnecessary.

## Critical dimension

Point evaluation is bounded for $n=2,3$. For $n=4$ the order-two
squared norms of scaled cutoffs remain constant, but their Hessians
have disjoint annular supports at scales $3^{-j}$. Averaging $N$
terms gives squared Hessian norm $O(N^{-1})$. The lower-order norms
decay geometrically before averaging. A neighborhood of the point
survives for each finite average. For $n>4$ a single shrinking
cutoff suffices. This verifies the stated distinction in all dimensions.
