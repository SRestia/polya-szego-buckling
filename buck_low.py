"""Direct fixed-dimension certificates for the revised Jensen range.

Run python buck_low.py for all three dimensions, or e.g. python buck_low.py 2.
This script starts from the scaled profiles and differentiates the quotient.
No Bessel zero or numerical approximation is supplied.
"""
import argparse
import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

q, t, w, u, g, h, i, j = sp.symbols("q t w u g h i j")


def verify(n):
    J = sp.Rational(n+2, 2)
    trial = sp.Rational((n+2)*(n+10), 3)
    mu = (trial - sp.Rational(n*n, 4) - 3*n - 5)/(3*J)
    assert mu == sp.Rational(n+10, 18)
    beta0 = J*(q+2)/(q+2+mu)
    beta = (beta0 + t*J)/(1+t)
    x = q/(q+2)
    W = q+x*beta
    M = n+8*q+28
    G = 16/(3*M)

    def D(expr):
        derivatives = {
            q: q*(q+2), w: u, u: (2*w-n+2)*u+2*w*(n-w),
            g: h, h: i, i: j,
        }
        return sum(expr.diff(v)*dv for v, dv in derivatives.items())

    P = u-w+1+(n-1)*g
    Z = w+1-(2*w-n+1)*g+h
    Y = w-1+(P+Z-D(Z))/(2*Z)
    H = sp.cancel(Z**2 * (D(Y)-Y) - P*Z*Y)
    assert sp.diff(H, u, 2).expand() == 4*g**2-4*g
    H = H.subs({g: G, h: D(G), i: D(D(G)), j: D(D(D(G)))})
    H = sp.cancel(M**6*H)
    lo = 2*W+q**2
    hi = lo+x**2*(q+2)*(J-beta)
    factor = 9*(q+2)**2*(18*(q+2)+n+10)**2*(1+t)**2
    for label, endpoint in (("lower", lo), ("upper", hi)):
        poly = sp.Poly(sp.cancel(factor*H.subs({w: W, u: endpoint})),
                       q, t, domain=sp.QQ)
        assert poly.degree_list() == (11, 2)
        assert all(c > 0 for c in poly.coeffs())
        witness = poly.coeff_monomial(q**2)
        assert witness > 0
        print(f"n={n} mu={mu} {label} degrees={poly.degree_list()} "
              f"terms={len(poly.terms())} min={min(poly.coeffs())} q^2={witness}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, nargs="?", choices=[2, 3, 4])
    selected = parser.parse_args().n
    for dim in ([selected] if selected else [2, 3, 4]):
        verify(dim)
