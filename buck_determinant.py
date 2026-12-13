"""Certificate for three endpoint choices in the radial determinant, n>=2.
Run python buck_determinant.py with python-flint installed, without -O.
"""
if not __debug__:
    raise RuntimeError('Run without -O or PYTHONOPTIMIZE')
from flint import fmpz_mpoly_ctx
ctx=fmpz_mpoly_ctx.get(('N','y','t','v'))
N,y,t,v=ctx.gens()
n=N+2
q=2*y*(y+2)
A=1+y+(2+y)*t
B=(2+y)*(1+t)
# F is a common denominator for T, W, Q.
F=2*(q+2)*B**2*(1+v)
T=q*(n+2)*A*B*(1+v)
W=q*F+T
Q=q*q*(F+v*(n+2)*A)
# H is a common denominator for G, DG and D^2G.
D=n+8*q+28
H=3*D**3
g=16*D**2
h=-128*q*(q+2)*D
i=-256*q*(q+2)*(D+(n+12)*q)
# Z and L have denominator F*H. YZ has denominator F^2*H.
Z=(W+F)*H-(2*W-(n-1)*F)*g+h*F
L=F*H+(W+Q+(n-1)*F)*g+(2*W-(n-2)*F)*(h//2)-(i//2)*F
YZ=(W-F)*Z+L*F
E=H+(n-2)*g
def make(a,d):
    # 4 E_actual * Y_actual * Z_actual * determinant(a/d),
    # multiplied by the positive factor (n-1)*F^2*H^3*d^2.
    return 4*E*(YZ*H*d*d-(Z*d-L*a)**2)-(n-1)*(2*g*d+h*a)**2*YZ

def mob(P,idx,A,B):
    # Substitute A/B for variable idx, homogenizing by B^degree.
    d=int(P.degrees()[idx])
    blocks=[{} for _ in range(d+1)]
    for key,c in P.to_dict().items():
        k=list(key)
        j=k[idx]
        k[idx]=0
        blocks[j][tuple(k)]=c
    return sum(ctx.from_dict(blocks[j])*A**j*B**(d-j) for j in range(d+1))

def check(label,p,positive_y):
    assert all(c>0 for c in p.coeffs() if c)
    witnesses=[k for k,c in p.terms() if k[0]==k[2]==k[3]==0 and c>0]
    assert witnesses and (positive_y or (0,0,0,0) in witnesses)
    print(label,p.degrees(),len(p),"positive terms, witness",min(witnesses))

upper=make(W,W+Q)
inner=make(n*F-W,n*F+W+Q)
S=60*q*q*F**2+20*T*q*F+3*T*T
outer=make(S,S+60*q*Q*F)
check("upper",upper,True)
check("inner y<1/16",mob(inner,1,y,16*(y+1)),True)
check("inner y>=1/16",mob(inner.compose(N+8*q-2,y,t,v),1,16*y+1,ctx.constant(16)),False)
check("outer",mob(outer,0,8*q*N-2*(N+1),N+1),True)
