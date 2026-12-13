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
C = 6*(q+2)
B = J*(C + (C+N)*t)/((C+N)*(1+t))
for name, endpoint in (("lower", L), ("upper", U)):
    R = sp.cancel(den * sp.factor(H.subs({w:W,u:endpoint})))
    poly = sp.Poly(R,q,N,b,domain=sp.QQ)
    assert poly.degree(b)==2
    F = sp.cancel(R.subs(b,B)*(C+N)**2*(1+t)**2)
    Q = sp.Poly(F.subs(N,z+2), q,z,t, domain=sp.QQ)
    assert Q.degree(t)==2
    assert all(c>0 for c in Q.coeffs() if c)
    c0, c2 = Q.coeff_monomial(q**2), Q.coeff_monomial(q**2*t**2)
    assert c0>0 and c2>0  # includes t=infinity after normalization
    print(name,"degree",Q.degree_list(),"positive terms",len(Q.terms()),
          "q^2 witnesses",c0,c2)
print("Both cases verified exactly.")
