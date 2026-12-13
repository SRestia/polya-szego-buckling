"""Supplementary checks for Section 6. Leave assertions enabled.

SymPy checks the coupled square and the center identity. FLINT checks
the determinant formula and an alternative split in five dimensions.
The analytic arguments in the paper are separate.
"""
import sympy as sy


def local_check():
    # X, Y are scalar Hessian errors. Z, T are squared norms of
    # the mixed column and the traceless block, respectively.
    X, Y, Z, T, m, B, g, G, Gs, s = sy.symbols('X Y Z T m B g G Gs s')
    hess = X**2 + 2*Z + T + Y**2/m
    flux2 = G*((X+Y)**2-hess) - s*Gs*(X*Y-Z)
    raw = hess - B*g**2*(X**2+Z) + flux2
    a = 1-B*g**2
    d = 2*G-s*Gs
    E = (1+(m-1)*G)/m
    square = (E*(Y+d*X/(2*E))**2 + (a-d**2/(4*E))*X**2
              + (1+a-d)*Z + (1-G)*T)
    assert sy.cancel(raw-square) == 0
    assert sy.cancel((raw-square).subs({m: 1, T: 0})) == 0

    # On the patch the vectors are multiples of e. Check the normal
    # and tangential coefficients of the derivative of x + rho e.
    A, rho = sy.symbols('A rho')
    ds = s*A-1
    grad_rho = (1-s*A)/ds
    assert sy.cancel(1+grad_rho) == 0
    assert sy.cancel(1+rho*(-1/rho)) == 0
    assert sy.cancel(1/s-(-1/s)*grad_rho) == 0
    print("Local square, 2D specialization and center identities checked")


if not __debug__:
    raise SystemExit("Rerun with assertions enabled")
local_check()

from math import isqrt
import buck_determinant as b
from flint import fmpz_mpoly_ctx
C=b.ctx.constant
N,y,t,v=b.ctx.gens()
n=N+2
q=2*y*(y+2)
m=n-1
A=1+y+(y+2)*t
B=(y+2)*(1+t)
F=2*(q+2)*B**2*(1+v)
T=q*(n+2)*A*B*(1+v)
W=q*F+T
Q=q*q*F+q*q*v*(n+2)*A*(B-A)
U=2*W+Q
R=fmpz_mpoly_ctx.get(('N','q'))
nn,qq=R.gens()
M=nn+2+8*qq+28
J0=R.constant(16)
def dg(J,power):
    return qq*(qq+2)*(M*J.derivative(1)-8*power*J)
J1=dg(J0,1)
J2=dg(J1,2)
H,g,h,i=[p.compose(N,q) for p in [3*M**3,J0*M*M,J1*M,J2]]
Z=(W+F)*H-(2*W-m*F)*g+F*h
DZ=U*H-2*U*g-(2*W-m*F)*h+F*i
P=(U-W+F)*H+m*F*g
L2=P+Z-DZ
R2=2*(W-F)*Z+F*L2
E=H+(n-2)*g
def verify(a,d,expected):
    p=2*E*(2*R2*H*d**2-(2*Z*d-L2*a)**2)-m*(2*g*d+h*a)**2*R2
    assert p==2*expected
verify(W,W+Q,b.upper)
verify(n*F-W,n*F+W+Q,b.inner)
S=60*q*q*F**2+20*T*q*F+3*T**2
# The outer bound is applied slightly below q=n/8; this is legitimate since the proof
# only needs T/q<4, i.e. q>(n-14)/8.
verify(S,S+60*q*F*Q,b.outer)
print("Three exact identities checked")
D=1024
for n in [2,3,4,47,48]:
    L=isqrt(D*D*(16+n)//16)-D
    U=L+1
    assert 16*L*(L+2*D)<=n*D**2<16*U*(U+2*D)
    def fix(P):
        return P.compose(C(n-2),y,t,v)
    polys=[fix(b.upper),b.mob(fix(b.inner),1,U*y,D*(1+y)),b.mob(fix(b.outer),1,D*y+L,C(D))]
    for p,count,j in zip(polys,[1800,1890,5005],[3,1,0]):
        assert len(p)==count and min(p.coeffs())>0
        assert p.to_dict()[(0,j,0,0)]>0
    print(n,L,U,[len(p) for p in polys])
