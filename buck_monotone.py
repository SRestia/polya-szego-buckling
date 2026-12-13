"""Exact algebra certificate for radial monotonicity, N>=2, shifted parameter.
One dependency: sympy. Run python buck_monotone.py, without -O.
"""
if not __debug__:
    raise RuntimeError('Run without -O or PYTHONOPTIMIZE')
import sympy as sp

N, q, b, w, u, z, t = sp.symbols("N q b w u z t")
x = q/(q+2)
J = (N+2)/2
m = N-1
g,h,i,j = sp.symbols('g h i j')
G = 2/(3*(q+2+(N+12)/8))

# Euler derivatives D = r d/dr. There is no need to differentiate any bounds.
def D(f):
    return (q*(q+2)*f.diff(q) + u*f.diff(w)
            + h*f.diff(g)+i*f.diff(h)+j*f.diff(i)
            + ((2*w-N+2)*u + 2*w*(N-w))*f.diff(u))

P = u-w+1 + m*g
Z = w+1 - (2*w-m)*g + D(g)
Y = w-1 + (P+Z-D(Z))/(2*Z)
LZ = (P+Z-D(Z))/2
H = sp.expand(Z**2*(u-w+1)+Z*(D(LZ)-LZ)-D(Z)*LZ-P*((w-1)*Z+LZ))
assert sp.degree(H, u) == 2
assert sp.cancel(H.diff(u,2) - 4*g*(g-1)) == 0
assert sp.cancel(Z*Y-((1-2*g)*w**2+N*w*g+u*g
                      +(2*w-N/2)*D(g)-D(D(g))/2)) == 0
print("concavity and YZ identity OK")
H=H.subs({g:G,h:D(G),i:D(D(G)),j:D(D(D(G)))})
den = 9*(q+2)**2*(N+8*q+28)**6
W = q+x*b
L = 2*W+q*q
U = L+x*x*(q+2)*(J-b)
# Parametrize the Jensen interval via t >= 0. The upper limit is not attained.
# Check the trial integrals, Laurent comparison and Jensen parameter.
# Integrating r^a (1-r^2)^d on [0,1] after binomial expansion.
def trial(a, d):
    return sum((-1)**j * sp.binomial(d, j)/(a+2*j+1) for j in range(d+1))

rayleigh = sp.cancel(16*trial(N+3, 2)/trial(N+1, 4))
assert sp.cancel(rayleigh - (N+2)*(N+10)/3) == 0
J0, M2, K = sp.symbols("J0 M2 K")
leading = q + J0 - (2*J0+M2)/q
residual = sp.expand(D(leading) - leading**2 + N*leading - K)
# Replacing K*x by K only changes negative powers of q.
assert sp.cancel(residual.coeff(q, 1) - 2*(J-J0)) == 0
assert sp.cancel(residual.coeff(q, 0).subs(J0, J)
                 - (3*M2-K+N**2/4+3*N+5)) == 0
mean_bound = sp.cancel((rayleigh - N**2/4 - 3*N - 5)/(3*J))
assert sp.cancel(mean_bound - (N+10)/18) == 0
C = 18*(q+2)
B = J*(C + (C+N+10)*t)/((C+N+10)*(1+t))
assert sp.cancel(B.subs(t, 0) - J*(q+2)/(q+2+mean_bound)) == 0
assert sp.cancel((1+t)*B - B.subs(t, 0) - t*J) == 0
print("Jensen lower bound and parameter coverage OK")
for name, endpoint in (("lower", L), ("upper", U)):
    R = sp.cancel(den * sp.factor(H.subs({w:W,u:endpoint})))
    poly = sp.Poly(R,q,N,b,domain=sp.QQ)
    assert poly.degree(b)==2
    F = sp.cancel(R.subs(b,B)*(C+N+10)**2*(1+t)**2)
    Q = sp.Poly(F.subs(N,z+2), q,z,t, domain=sp.QQ)
    assert Q.degree(t)==2
    assert all(c>0 for c in Q.coeffs() if c)
    c0, c2 = Q.coeff_monomial(q**2), Q.coeff_monomial(q**2*t**2)
    assert c0 == 49927128883200 and c2 == 77249131315200  # includes t=infinity after normalization
    print(name,"degree",Q.degree_list(),"positive terms",len(Q.terms()),
          "q^2 witnesses",c0,c2)
print("Both cases verified exactly.")
