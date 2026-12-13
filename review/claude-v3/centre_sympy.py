"""Referee's independent symbolic checks for the centre step (rigidity.tex 138-153)
and the ball mode (paper.tex Sec. 2). No code shared with the authors.

1. For a radial function w(x)=u(|x|) in R^3 (generic u), with p=-u', A=-p'/p,
   C=-1/r, e=-x/r: D^2 w = p(A e e^T + C Pi), |grad w| = p, grad log w = e/s, s=u/p.
2. Conversely, the deduction: if D^2U = P(A(rho) e e^T - Pi/rho) with e=grad U/P and
   s(rho)=U/P, then grad P = P A e, De = -Pi/rho, grad rho = -e, D(x+rho e) = 0.
   (Checked as an algebraic consequence: we plug in the general formulas.)
3. Ball mode: X(r) = sum_j (-1)^j Gamma(nu+1)/(j! Gamma(nu+j+1)) (r/2)^{2j} satisfies
   X''+(n-1)X'/r+X=0 (series in r^2, so entire), hence Delta^2 w = -Delta w for w=X+c.
"""
import sympy as sp

x1, x2, x3 = sp.symbols('x1 x2 x3', real=True)
X = sp.Matrix([x1, x2, x3])
r = sp.sqrt(x1**2 + x2**2 + x3**2)
u = sp.Function('u')
rr = sp.symbols('r', positive=True)

w = u(r)
H = sp.hessian(w, (x1, x2, x3))
up = sp.diff(u(rr), rr)
upp = sp.diff(u(rr), rr, 2)
p = -up
A = -sp.diff(p, rr) / p
C = -1 / rr
e = -X / r
Pi = sp.eye(3) - e * e.T
target = (p * (A * e * e.T + C * Pi)).subs(rr, r)
diff = (H - target).applyfunc(sp.simplify)
assert diff == sp.zeros(3, 3), diff
grad = sp.Matrix([sp.diff(w, v) for v in (x1, x2, x3)])
assert sp.simplify(grad.dot(grad) - (p**2).subs(rr, r)) == 0
s = (u(rr) / p)
assert (grad / w - e / s.subs(rr, r)).applyfunc(sp.simplify) == sp.zeros(3, 1)
print("1. radial Hessian / gradient identities OK")

# 2. algebraic deduction with symbolic unit vector e and scalars
e1, e2, e3, P, a, rho, sv = sp.symbols('e1 e2 e3 P A rho s', real=True)
ev = sp.Matrix([e1, e2, e3])
unit = {e3: sp.sqrt(1 - e1**2 - e2**2)}
I3 = sp.eye(3)
Pim = I3 - ev * ev.T
Hs = P * (a * ev * ev.T - Pim / rho)
gradP = Hs * ev  # grad P = H e  (P = |grad U|)
assert (gradP - P * a * ev).subs(unit).applyfunc(sp.simplify) == sp.zeros(3, 1)
De = Pim * Hs / P  # D(gradU/P) = Pi H / P
assert (De + Pim / rho).subs(unit).applyfunc(sp.simplify) == sp.zeros(3, 3)
# grad(U/P) = e - (U/P) gradP/P = (1 - s A) e ; s'(rho) = s A - 1
grad_s = ev - sv * gradP / P
sprime = sv * a - 1
grad_rho = grad_s / sprime
assert (grad_rho + ev).subs(unit).applyfunc(sp.simplify) == sp.zeros(3, 1)
Dcentre = I3 + ev * grad_rho.T + rho * De  # D(x + rho e)
assert Dcentre.subs(unit).applyfunc(sp.simplify) == sp.zeros(3, 3)
print("2. centre deduction OK")

# 3. Bessel series for X and the buckling equation for w = X + c
n = sp.symbols('n', positive=True)
nu = n / 2 - 1
c = sp.symbols('c')
Nterm = 8
Xs = sum((-1)**j * sp.gamma(nu + 1) / (sp.factorial(j) * sp.gamma(nu + j + 1)) * (rr / 2)**(2 * j)
         for j in range(Nterm))
res = sp.diff(Xs, rr, 2) + (n - 1) / rr * sp.diff(Xs, rr) + Xs
res = sp.expand(sp.gammasimp(sp.expand(res)))
# residual must be the truncation term only (degree 2*(Nterm-1))
poly = sp.Poly(sp.simplify(res), rr)
low = [cf for (deg,), cf in poly.terms() if deg < 2 * (Nterm - 1)]
assert all(sp.simplify(cf) == 0 for cf in low), low
print("3. X''+(n-1)X'/r+X=0 term by term OK (series in r^2, entire)")
lap = lambda f: sp.diff(f, rr, 2) + (n - 1) / rr * sp.diff(f, rr)
wv = Xs + c
# Delta^2 w + Delta w = Delta(Delta w + w) = Delta(-X + X + c) up to truncation
expr = sp.expand(lap(lap(wv)) + lap(wv))
poly2 = sp.Poly(sp.simplify(sp.gammasimp(expr)), rr)
low2 = [cf for (deg,), cf in poly2.terms() if deg < 2 * (Nterm - 2)]
assert all(sp.simplify(cf) == 0 for cf in low2), low2
print("   Delta^2 w = -Delta w (harmonic part U+Delta U = c constant) OK")
