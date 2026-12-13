"""Exact local algebra. Requires Python and SymPy. No floating-point calls."""
import sympy as sy

A,C,m,G,Z,y,f,s,Gp=sy.symbols('A C m G Z y f s Gp')
# independent variables A,C,m,G,Z,y,f,s. Eliminate all first derivatives.
Ap=A**2+m*C*A+1-m*C**2
Cp=C**2
sp=s*A-1
Gp=Z+(2*A+(m-2)*C)*G-A+2*C
V=Ap+m*C**2*G
Zp=V+2*(A-y)*Z
fp=(A-y)*f
def diff(e):
    return sum(sy.diff(e,v)*d for v,d in [(A,Ap),(C,Cp),(s,sp),(G,Gp),(Z,Zp),(f,fp)])

def check(label,res):
    if sy.cancel(res)!=0:
        raise ArithmeticError(label,sy.cancel(res))
    print(label,'OK')
L=Z/f**2
B=L/y
R=diff(L)-(m*C+y)*L
b=Z-A-m*C*G
z=fp/sp
g=f-s*z
d=2*G-s*Gp/sp
E=(1+(m-1)*G)/m
a=1-B*g**2
check('L prime',diff(L)-V/f**2)
check('L double prime',diff(V/f**2)-(m*C+2*y)*V/f**2-m*C**2*L)
check('g formula',B*g**2-Z/y*((1-s*y)/(1-s*A))**2)
check('PX',2*b-s*diff(b)/sp-2*B*z*g+2*a*A+d*m*C)
check('P tau',b+Gp/sp+d*A+2*E*m*C)
check('P squared',-1-B*z*z+R*f*f+diff(b)/sp-a*A**2-d*m*A*C-E*m**2*C**2)
# Independent series at the center through the first nonzero y term.
a0,g0,g2,r=sy.symbols('a0 g0 g2 r')
A0=-1/r+a0*r
C0=-1/r
G0=g0+g2*r**2
Z0=G0.diff(r)-(2*A0+(m-2)*C0)*G0+A0-2*C0
V0=A0.diff(r)+m*C0**2*G0
Y0=sy.cancel(A0+(V0-Z0.diff(r))/(2*Z0))
check('center derivative',sy.cancel(Y0/r).subs(r,0)-(m+3)*(a0*g0-g2)/(1+m*g0))
