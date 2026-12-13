# The first clamped buckling load in every dimension

[Read the manuscript](paper.pdf) · [LaTeX source](paper.tex) · [Verification notes](CHECKS.md)

This AI-generated preprint proposes a proof of the Pólya–Szegő buckling inequality in every integer dimension $n\ge2$. The claim is about the volume-constrained minimum. The proof allows sign changes and arbitrary open sets of finite positive volume. It does not classify minimizers or assert the stronger comparison with the first Dirichlet eigenvalue on the same set.

**Review status** — Internal mathematical and exact arithmetic checks only. No external peer review or formal proof assistant verification has been obtained.

The main idea is to start with the Hessian correction and recover a nonlinear energy that admits rearrangement. The radial construction builds on [Dai, Sun and Zhang](https://arxiv.org/abs/2611.15243v2). The proof here uses one formula throughout the dimensional range.

## Reproduce the checks

Run in a fresh Python environment. Python 3.13.9 was used for the recorded checks. Leave assertions enabled.

```sh
python -m pip install -r requirements.txt
python verify_local.py
python buck_monotone.py
python buck_determinant.py
```

The last two scripts expand the polynomials in Section 5. No floating point evaluation of a Bessel zero is needed. The first script checks identities from Sections 2 and 3. The geometric, variational and analytic arguments must also be checked in the manuscript.

To typeset the paper, use a LaTeX installation with the AMS packages and run the following twice.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error paper.tex
```
