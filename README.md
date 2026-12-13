# The first clamped buckling load in every dimension

[Read the manuscript](paper.pdf) · [LaTeX source](paper.tex) · [Verification notes](CHECKS.md)

This AI-generated preprint proposes a proof of the Pólya–Szegő buckling inequality in every integer dimension $n\ge2$. The claim is about the volume-constrained minimum. The proof allows sign changes and arbitrary open sets of finite positive volume. It does not classify minimizers or assert the stronger comparison with the first Dirichlet eigenvalue on the same set.

**Revision 2.** The initial proof used an incorrect constant in the Bessel tail estimate. The correction uses $M_2/J\le(n+10)/18$ in all dimensions and recomputes the two monotonicity certificates. See [the correction and reproduction notes](CHECKS.md#correction-to-the-first-version).

**Review status** — Complete (December 14, 2026). The proof was reviewed by two AI model families. GPT-6.3 sessions not involved in writing it reviewed the full manuscript. An independent Claude (Opus 5.5) review found the Jensen-bound error corrected in Revision 2, and a second non-author Claude review of the revision rederived the corrected bound, checked the parameter coverage in all dimensions, reran every script in an isolated directory and spot-checked the monotonicity inequality numerically at 50-digit precision; it found no remaining gap. No external peer review or formal proof assistant verification has been obtained.

The main idea is to start with the Hessian correction and recover a nonlinear energy that admits rearrangement. The radial construction builds on [Dai, Sun and Zhang](https://arxiv.org/abs/2611.15243v2). The proof here uses one formula throughout the dimensional range.

## Reproduce the checks

Run in a fresh Python environment. Python 3.13.9 was used for the recorded checks. Leave assertions enabled.

```sh
python -m pip install -r requirements.txt
python verify_local.py
python buck_monotone.py
python buck_monotone_integer.py
python buck_low.py
python buck_determinant.py
```

The two monotonicity scripts independently expand the same two polynomials in Section 5. For a separate low-dimensional check, run `python buck_low.py 2` or replace 2 by 3 or 4. See the [full reproduction log](REPLAY.txt). The last script checks the four remaining expansions. No floating point evaluation of a Bessel zero is needed. The first script checks identities from Sections 2 and 3. The geometric, variational and analytic arguments must also be checked in the manuscript.

To typeset the paper, use a LaTeX installation with the AMS packages and run the following twice.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error paper.tex
```
