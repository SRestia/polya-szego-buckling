"""Independent integral clearing of the two S1 endpoint checks (python-flint)."""
from flint import fmpz_mpoly_ctx
if not __debug__:
    raise RuntimeError('normal Python required')
ctx=fmpz_mpoly_ctx.get(('q','z','t'))
q,z,t=ctx.gens()
n=2+z
m=n-1
C=18*(q+2)
K=2*(q+2)*(C+n+10)*(1+t)
M=n+8*q+28
F=3*M**4
# G=16/(3M); derive D^kG=J[k]/(3M^(1+k)) by quotient rule.
J=[ctx.constant(16)]
for k in range(3):
    J.append(q*(q+2)*(M*J[-1].derivative(0)-8*(k+1)*J[-1]))
g,h,i,j=(J[k]*M**(3-k) for k in range(4))
# W and U carry denominator K; G through D^3G carry denominator F.
W=q*K+q*(n+2)*(C+(C+n+10)*t)
Ulo=2*W+q*q*K
Uhi=Ulo+q*q*(n+2)*(n+10)
for idx,U in enumerate([Ulo,Uhi]):
    # DU has denominator K^2.
    DU=(2*W-(n-2)*K)*U+2*W*(n*K-W)
    # Z, DZ, P and L have denominator KF.
    Z=(W+K)*F+(m*K-2*W)*g+K*h
    DZ=U*(F-2*g)+(m*K-2*W)*h+K*i
    P=(U-W+K)*F+m*K*g
    L=K*F+(U-W+m*K)*g+W*h-((m-1)*K*h+K*i)//2
    assert 2*L==P+Z-DZ
    # DL and YZ have denominator K^2 F.
    DL=(DU-K*U)*g+K*(2*U-W+m*K)*h+K*W*i-((m-1)*K*K*i+K*K*j)//2
    YZ=(W-K)*Z+K*L
    # Numerator denominator K^3 F^2. Remove KM^2, retaining four times the paper normalization.
    H=Z*Z*(U-W+K)+Z*(DL-K*L)-K*L*DZ-P*YZ
    Q=H//(K*M*M)
    assert Q*(K*M*M)==H
    assert Q.degrees()==(11,10,2)
    assert len(Q)==[214,217][idx]
    assert min(Q.coeffs())>0
    assert Q.to_dict()[(2,0,0)]==4*49927128883200
    assert Q.to_dict()[(2,0,2)]==4*77249131315200
    print(idx, Q.degrees(),len(Q), min(Q.coeffs()),Q.to_dict()[(2,0,0)],Q.to_dict()[(2,0,2)])
