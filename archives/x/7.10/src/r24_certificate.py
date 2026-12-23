"""Exact rational checks for R24 geometry and a finite penalty benchmark."""
from fractions import Fraction as F
from pathlib import Path
import json, sys
s=F(1,180); D2=F(23,8); Rp=F(54); RV=F(648); RA=F(81,2); h=F(1,3)
assert F(17,20)**2 < F(3,4)
assert D2 == 1+2*F(5,2)**2*F(3,20)
# Integrals of inverse Jacobians, computed by their antiderivatives.
I3=(F(1,2)**-2-1)/2; I2=F(1,2)**-1-1
assert I3==F(3,2) and I2==1
CB=2*I3*(2*F(1,6))**4/(2*s)
CP=(2*I3*D2**2*(Rp+1)+2*D2*Rp*CB)/s
CF=(2*D2**2*(I2/h+I3*RA)+2*D2*RA*CB)/s
K=1+F(9,2)**2/(2*s); J=44*CP*K
CG=4*CP+2*RV*J; CS=4*CF+2*CG
assert CB==F(10,3) and CP==F(6908625,16) and CF==F(10541475,32)
assert CG==F(179595351221625,4) and CS==F(718381415427975,8)
tau=2/CG; B2=CS/2; hard=1/(1/tau+500*B2)
k=tau/2; gap=tau-k; robust=F(99,101)*tau-F(101,99)*k
assert hard==F(8,179774949208215375) and robust>0
ratios=[F(7344120988620000)/CG,F(16061593979134639541250)/CS,hard*4015398498455720379622500]
assert ratios[0]>163 and all(x>178000000 for x in ratios[1:])
# a matrix is [[3,1],[1,2]], S=(0,1). T*T has eigenvalues 0,10/9.
G=[[F(1,9),-F(1,3)],[-F(1,3),F(1)]]
rows=[]
for kap in map(F,(1,10,100,1000,10000)):
    det=3*(2+kap)-1
    R=[[(2+kap)/det,-1/det],[-1/det,3/det]]
    R[0][0]-=F(1,3)
    assert all(R[i][j]==G[i][j]/(kap+F(5,3)) for i in range(2) for j in range(2))
    assert 0<kap/(kap+F(5,3))<1
    # k*S*R_k + T = (1-k/(k+5/3))*T
    assert kap*R[1][0]+F(1,3)==(1-kap/(kap+F(5,3)))/3
    assert kap*R[1][1]-1==-(1-kap/(kap+F(5,3)))
    rows.append({'kappa':str(kap),'scaled_resolvent_norm':str(F(10,9)*kap/(kap+F(5,3))), 'exact_coefficient_error':str(F(10,9)*(1-kap/(kap+F(5,3))))})
vals=dict(C_ball=CB,C_patch=CP,C_face=CF,K=K,J=J,C_global=CG,C_seam=CS,tau_lower=tau,B_squared_upper=B2,hard_eigenvalue_lower=hard,kappa=k,cluster_gap_lower=gap,one_percent_gap_lower=robust,bulk_improvement=ratios[0],trace_improvement=ratios[1],hard_improvement=ratios[2])
out={name:{'exact':str(x),'decimal':float(x)} for name,x in vals.items()}
out['penalty_benchmark']=rows
out['penalty_limit_norm']='10/9'
text=json.dumps(out,indent=2)+'\n'
if len(sys.argv)>1: Path(sys.argv[1]).write_text(text)
print(text,end='')
