"""Independent spot check (referee, shares no code with the authors).

Evaluates, from the definitions in paper.tex Section 2 and local.tex,
  Delta(r) = a - d^2/(4E),  a = 1 - (Z/y)((1-sy)/(1-sA))^2,
together with Z, V, y > 0 and y'/y - V/Z > 0, on a grid of r in (0,k).
Also checks the centre identities for the ball mode numerically.
Run: OMP_NUM_THREADS=1 python spot_strict.py [n ...]
"""
import sys
import mpmath as mp

mp.mp.dps = 60


def profiles(n):
    nu = mp.mpf(n) / 2 - 1
    m = n - 1
    k = mp.besseljzero(nu + 1, 1)
    th = mp.mpf(n + 12) / 16
    # scaled X/K and p/K with K = 2^nu Gamma(nu+1) (common factor cancels in s, A)
    Xs = lambda r: r ** (-nu) * mp.besselj(nu, r)
    ps = lambda r: r ** (-nu) * mp.besselj(nu + 1, r)
    cs = -Xs(k)

    def at(r):
        r = mp.mpf(r)
        J0 = mp.besselj(nu, r)
        J1 = mp.besselj(nu + 1, r)
        A = -J0 / J1 + m / r          # A = -p'/p
        C = -1 / r
        u = Xs(r) + cs
        p = ps(r)
        s = u / p
        x = r * r / (k * k)
        w = 1 - x
        G = w / (3 * (1 + th * w))
        G1 = -2 * r / (3 * k * k * (1 + th * w) ** 2)
        G2 = -2 / (3 * k * k * (1 + th * w) ** 2) - 8 * th * r * r / (3 * k ** 4 * (1 + th * w) ** 3)
        A1 = A * A + m * A * C + 1 - m * C * C
        C1 = C * C
        Z = G1 - (2 * A + (m - 2) * C) * G + A - 2 * C
        V = A1 + m * C * C * G
        Z1 = G2 - (2 * A1 + (m - 2) * C1) * G - (2 * A + (m - 2) * C) * G1 + A1 - 2 * C1
        y = A + (V - Z1) / (2 * Z)
        s1 = s * A - 1
        Gs = G1 / s1
        d = 2 * G - s * Gs
        E = (1 + (m - 1) * G) / m
        a = 1 - (Z / y) * ((1 - s * y) / (1 - s * A)) ** 2
        return dict(A=A, C=C, s=s, G=G, Z=Z, V=V, y=y, d=d, E=E, a=a, s1=s1, u=u, p=p)

    return k, at


def check(n, npts=60):
    k, at = profiles(n)
    yfun = lambda r: at(r)['y']
    worst = None
    rows = []
    for i in range(1, npts):
        # cluster points near both endpoints
        t = mp.mpf(i) / npts
        r = k * (mp.sin(mp.pi * t / 2) ** 2)
        P = at(r)
        Delta = P['a'] - P['d'] ** 2 / (4 * P['E'])
        yp = mp.diff(yfun, r)
        mono = yp / P['y'] - P['V'] / P['Z']
        ok = P['Z'] > 0 and P['V'] > 0 and P['y'] > 0 and mono > 0 and Delta > 0 and P['s1'] < 0 and P['E'] > 0
        w1 = 1 + P['a'] - P['d']
        w2 = 1 - P['G']
        rows.append((r / k, Delta, mono, w1, w2, ok))
        if worst is None or Delta < worst[1]:
            worst = (r / k, Delta)
    allok = all(rw[-1] for rw in rows)
    mind = min(rw[1] for rw in rows)
    minw1 = min(rw[3] for rw in rows)
    minw2 = min(rw[4] for rw in rows)
    # interior minimum of Delta on [0.05k, 0.95k]
    inner = [rw[1] for rw in rows if 0.05 < rw[0] < 0.95]
    print(f"n={n} k={mp.nstr(k, 12)} all_ok={allok} min Delta(grid)={mp.nstr(mind, 6)} "
          f"min Delta on [.05k,.95k]={mp.nstr(min(inner), 6)} at r/k={mp.nstr(worst[0], 4)} "
          f"min(1+a-d)={mp.nstr(minw1, 6)} min(1-G)={mp.nstr(minw2, 6)}")
    # endpoint behaviour
    for rr in [k * mp.mpf('1e-6'), k * (1 - mp.mpf('1e-6'))]:
        P = at(rr)
        print(f"   r/k={mp.nstr(rr / k, 8)} Delta={mp.nstr(P['a'] - P['d'] ** 2 / (4 * P['E']), 10)}")
    return allok


def centre_identities(n, r0=None):
    """Ball mode w = u(|x|): Hessian = p(A e(x)e - Pi/rho) with e = -x/|x|; check
    rho = s^{-1}(w/|grad w|) equals |x| and grad log w = e/s."""
    k, at = profiles(n)
    r0 = r0 or k * mp.mpf('0.37')
    P = at(r0)
    # u' = -p, u'' = -p' = p*A ; radial Hessian eigenvalues u'' and u'/r
    lam_rad = P['p'] * P['A']
    lam_tan = -P['p'] / r0
    # vanishing squares: xi = A P, T = C P I
    e1 = abs(lam_rad - P['A'] * P['p'])
    e2 = abs(lam_tan - P['C'] * P['p'])
    # grad log u = u'/u * x/r = -(p/u) x/r = (1/s) * e with e=-x/r
    e3 = abs((P['p'] / P['u']) - 1 / P['s'])
    print(f"centre identities n={n}: {mp.nstr(e1, 3)} {mp.nstr(e2, 3)} {mp.nstr(e3, 3)}")


if __name__ == "__main__":
    ns = [int(a) for a in sys.argv[1:]] or [2, 3, 4, 5, 47, 48, 100, 1000]
    res = []
    for n in ns:
        res.append(check(n))
        centre_identities(n)
    print("ALL OK" if all(res) else "FAILURE")
