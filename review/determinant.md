# Internal AI check of the strict determinant inequality

**Result.** In the open interval $0<r<k$, the calibration matrix on the two scalar Hessian errors is positive definite for every integer $n\ge 2$. The computation includes the split $q=n/8$. No strict claim at either radial endpoint, or uniform positive lower bound as $r$ approaches an endpoint, is needed. This internal AI check concerns the determinant and its use for equality. It does not establish global rigidity by itself and has no standing as external human review.

## Replay

I copied all five Python files into a separate directory, verified that each copy had the same SHA-256 digest as its source, and ran the following commands with assertions enabled, Python 3.13.9, python-flint 0.9.0 and SymPy 1.14.0.

    python -B verify_local.py
    python -B buck_monotone.py
    python -B buck_monotone_integer.py
    python -B buck_low.py
    python -B buck_determinant.py

All exited successfully. The versions and standard output matched the corresponding lines of `REPLAY.txt` exactly after splitting into lines. The seven identities, the two monotonicity counts 214 and 217, both integer polynomial checks and all six 30-term low-dimensional tests agreed. The determinant counts are recorded below. The corrected Jensen constant $(n+10)/18$ enters the monotonicity proof. The determinant uses the independent, sharper tail interval in the manuscript.

| File | SHA-256 of Git blob contents (LF) |
|---|---|
| verify_local.py | f94f4e20e546552d12c18b2f16a6c9f120cdb90602eba4ffe8cd1dfe71a36180 |
| buck_monotone.py | 8075b4081c353980095bdd4f68dc59ec3344a17a1e438e6d9650d39181390610 |
| buck_monotone_integer.py | 32885db6122877a1de0d846baed3cbcf55f71956fa3169dc4e885349ec5b5dad |
| buck_low.py | fb2401bd1d2661202fef7e9113681bfb33308d76fc36662ae87558a23e4b6b39 |
| buck_determinant.py | 3231d4107dbe062a15e465be04f6033a6c7599e155d023e519fab05671b8b57f |

## From the radial interval to the certificate

Take the notation of the sign estimates. The quantity certified is
$$
 \mathcal D(j)=a-\frac{d^2}{4E}
  =1-\frac{(\mathcal Z-j\mathcal L)^2}{\mathcal Y\mathcal Z}
       -\frac{(2G+jh)^2}{4E}.
$$
Indeed $s'=sA-1$ gives $d=2G+jh$, and $y-A=\mathcal L/(r\mathcal Z)$ gives the first square using the formula for $Bg^2$. Here $E>0$ and $\mathcal Z>0$. Also $i=D^2G=h[2+2q(n+12)/(n+8q+28)]\le 2h<0$. In $\mathcal Y\mathcal Z$, completing the square in $(1-2G)W^2+2Wh$ costs at most $h^2/(1-2G)$, strictly less than $2|h|$ since $G\le8/45$ and $|h|<2/3$. The terms $-nh/2-i/2$ alone cover this cost. Thus the denominators are positive and $\mathcal D$ is concave in $j$.

I checked the coverage of the actual multiplier, including the following steps.

* The moment identities give $j^{-1}=1+\sum b_i^2 M_i/\ell$. The difference $M_i-M_l$ equals $(b_i-b_l)$ times an integral with a nonnegative integrand. Covariance with weights $b_i/W$ therefore gives $\sum b_i^2M_i\ge Q\ell/W$, hence the upper endpoint U.
* For the inner lower endpoint I, substitution of $(n-W)/r^2$ for $\ell$ in the increasing fractional map has denominator $(n+W+Q)/r^2>0$. The true value of $\ell$ is larger by $c/(rp)>0$. The denominator at $\ell$ is positive by the moment identities.
* For O, $q>n/8$ implies $0<T/q<4$. Since $M_1$ is maximal, the displayed bound $M_1/\ell\le1/S$ suffices. The comparison density ratio has log derivative $T/q-\sum_{i\ge2}(b_i/q)/(1-b_i x/q)\le0$ on $[0,1]$. The exponential tail bound through the cubic term follows by a geometric majorant of ratio $z/5$ starting at degree four. Re-expanding the residual after multiplication by $1440(5-z)/z^4$ gives $20+16z-3z^2>0$ on $0<z<4$. Here $z=T/q$ only in this bullet.

For the determinant parameters, strict weighted Cauchy鈥揝chwarz gives $\sum v_\ell^2<(q+2)\beta(1-\beta/J)$ since the $v_\ell$ differ, yielding the stated strict upper bound for $Q$. For the lower bound on $\beta$, I recomputed the forcing in the equation for $T-F_0$. It is $x[k^2-J^2+(n+2)/(1+\sqrt{1-x})-5(n+2)/(2\sqrt{1-x})]$. The bracket decreases strictly. The integrating factor times $T-F_0$ vanishes at both ends and has derivative of the sign of this bracket. Hence $T>F_0$ in the interior. With $q=2\eta(\eta+2)>0$ these bounds ensure finite nonnegative $t,v$. In particular $B_0-A_0=1$, which recovers the numerator of $Q$ in the script.

## Strictness in every dimension

The positive factor applied to $\mathcal D(j)$ for $j=a_0/b_0$ is
$$
 4E\mathcal Y\mathcal Z\,(n-1)F^2H^3 b_0^2 .
$$
In particular $R_0=F^2H\mathcal Y\mathcal Z$ represents the product. I reconstructed all three cleared polynomials from the Euler derivative of $\mathcal Z$ and the quotient rule for $G$, retaining $2\mathcal L=P+\mathcal Z-D\mathcal Z$ to avoid halving polynomial coefficients. All three exact identities passed. The additional calculation is reproducible below.

| Case | Inverse substitution for the physical data | Positive coefficients | Positive term |
|---|---|---:|---|
| U | $N=n-2,\ z=\eta$ | 17275 | $z^3$ |
| I with $\eta<1/16$ | $N=n-2,\ z=16\eta/(1-16\eta)$ | 24570 | $z$ |
| I with $\eta\ge1/16$ | $N=n-8q,\ z=\eta-1/16$ | 19120 | $1$ |
| O | $N=n/(8q-n),\ z=\eta$ | 70798 | $z^5$ |

For the inner rows $q\le n/8$. For the outer row $q>n/8$. Each row has zero negative coefficients. Each listed term stays strictly positive on its full domain, including $N=0$ when allowed. At $\eta=1/16$ the second inner row uses the constant term. At $q=n/8$ the applicable inner row is valid even when the second row's dimension variable $n-8q$ vanishes. This proves strictness at both ends of each multiplier interval. Concavity gives strictness throughout.

In particular
$$
 aX^2+dXY+EY^2=E\left(Y+\frac{dX}{2E}\right)^2+\mathcal D(j)X^2
$$
vanishes only for $X=Y=0$. The mixed-vector and traceless-block weights are also strictly positive because $1+a-d\ge1/3$ and $1-G\ge2/3$. For $n=2$ the traceless block has dimension zero. Thus vanishing of the local remainder where $U>0$ and $P=|\nabla U|>0$ forces $\xi=AP,\ \tau=mCP,\ \zeta=0,\ T_0=0$ in the local frame. A negative branch is treated after changing the sign of $U$.

## Additional fixed-dimension check with a different split

I repeated the integer coefficient test after specializing $n$ before the final parameter transformations. Put $D_0=1024$ and $L=\lfloor D_0(\sqrt{1+n/16}-1)\rfloor$. The exact switch $q=n/8$ has $\eta$ between $L/D_0$ and $(L+1)/D_0$, with the latter bound strict. For I use $\eta=(L+1)z/[D_0(1+z)]$ and for O use $\eta=L/D_0+z$. This creates overlap and removes the split at $1/16$. U keeps $\eta=z$. The new three polynomials have respectively 1800, 1890 and 5005 positive coefficients and no negative coefficients, with witnesses $z^3,z,1$ in every tested dimension.

| $n$ | $L$ | $L+1$ |
|---:|---:|---:|
| 2 | 62 | 63 |
| 3 | 91 | 92 |
| 4 | 120 | 121 |
| 47 | 1007 | 1008 |
| 48 | 1024 | 1025 |

The additional check in [verify_rigidity.py](../verify_rigidity.py) uses the same integer polynomial library and imports the original script for the comparison polynomials and its homogenization helper. It recomputes the scaled derivatives and numerator identities separately. Run from the directory containing the scripts with assertions enabled.
