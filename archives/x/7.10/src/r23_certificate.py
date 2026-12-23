"""Exact rational geometry and elasticity constants; no FEM or sampling."""
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path
b=F(1,6); s=b*b/5; D=F(5,2); h=F(1,3); K=25/s
Rp=F(54); V=F(648); A=F(81,2)
assert F(17,20)**2 < F(3,4)
assert F(3,4)<F(7,8)**2
assert b+(2+b)*F(3,20)<F(1,2)
assert 1+F(5,2)*F(22,7)/6 < D
assert F(2)*F(2)*F(1,24)==b  # lower sine chord, strict interior
assert F(2)*F(1,4)-b==h
assert F(27,2)*F(22,7)<Rp and 162*F(22,7)<V
CB=320*b*b
CP=(16*D**4*Rp+2*D**2*Rp*CB)/s
J=176*CP*K
CG=4*CP+2*V*J
CF=(2*D**4*(4/h+4*A)+2*D**2*A*CB)/s
CS=6*CF+6*A*(J+2*K*CG)
tau=2/CG; Bs=CS/2
# R13 rigid matrices: M/pi^2 = M0; 4G/pi = A0
M0=[F(1),F(1),F(1),F(69,32),F(69,32),F(67,16)]
A0=[[F(0) for _ in range(6)] for _ in range(6)]
for i,x in enumerate([1,1,1,F(1,16),F(33,8),F(65,16)]): A0[i][i]=F(x)
A0[1][5]=A0[5][1]=F(2)
A0[2][4]=A0[4][2]=-F(2)
def posdef(M):
    M=[row[:] for row in M]; piv=[]
    for k in range(len(M)):
        d=M[k][k]; assert d>0; piv.append(d)
        for i in range(k+1,len(M)):
            for j in range(k+1,len(M)): M[i][j]-=M[i][k]*M[k][j]/d
    return piv
lo=posdef([[A0[i][j]-(F(22,7)/500*M0[i] if i==j else 0) for j in range(6)] for i in range(6)])
hi=posdef([[(3*M0[i] if i==j else 0)-A0[i][j] for j in range(6)] for i in range(6)])
d=F(1,500); kappa=tau/2
lower=1/((1/kappa+Bs)/d+1/tau)
hard=1/(Bs/d+1/tau)
gap=tau-kappa
robust=F(99,101)*tau-F(101,99)*kappa
assert lower>0 and hard>lower and gap>0 and robust>0
# Bounded log-Gaussian profile: 24 exp(-25/2) < 1/10000.
N=40
exp_lower=sum((F(25,2)**n/factorial(n) for n in range(N+1)),F(0))
assert exp_lower>240000
assert 1-F(3,500)>F(99,100) and 1/(1-F(3,500))<F(101,100)
vals=dict(C_ball=CB,C_patch=CP,J=J,C_global=CG,C_face=CF,C_seam=CS,tau_lower=tau,B_squared_upper=Bs,kappa=kappa,odd_eigenvalue_lower=lower,hard_eigenvalue_lower=hard,cluster_gap_lower=gap,one_percent_gap_lower=robust,gaussian_failure_upper=F(24)/exp_lower)
out={k:{'exact':str(v),'decimal':float(v)} for k,v in vals.items()}
out['rigid_lower_ldl_pivots']=[str(x) for x in lo]
out['rigid_upper_ldl_pivots']=[str(x) for x in hi]
print(json.dumps(out,indent=2))
if __name__=='__main__':
    import sys
    if len(sys.argv)>1: Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+'\n')
