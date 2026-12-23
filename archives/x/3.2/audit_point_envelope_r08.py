"""Independent double-precision point comparison to direct 12-state matrix envelope.
Not a proof of global coverage; domain and remainder proofs are in audit_dual_r08.py.
"""
import json,subprocess,sys
from pathlib import Path
import numpy as np
from verify_r07 import model,PH,PC,J,geometric,AUX
from calibrated_r07 import cal
from verify_r06 import finiteV
rng=np.random.default_rng(12308);N=100; worst=0.; max_gap=0.; min_gap=1.
points=np.column_stack([rng.uniform(.1,1.6,200),rng.uniform(.1,8,200),rng.uniform(.0000454,.01,200),rng.uniform(0,.14158,200)])
input_str=''.join(' '.join(format(v,'.17g') for v in row)+'\n' for row in points)
proc=subprocess.run([sys.argv[1] if len(sys.argv)>1 else '/tmp/qtur_dual','points'],input=input_str,text=True,check=True,capture_output=True)
bounds=np.array([[float(v) for v in line.split()] for line in proc.stdout.splitlines()]);assert len(bounds)==len(points)
for (x,y,e,w),(lo,hi) in zip(points,bounds):
    m=model(PH,PC,x,y);l=np.sin(w)**2;s=m['s'];q=np.array([1-2*e,e,e]);E=.02*np.log(q[0]/q[1]);P=np.zeros((12,12)); M,B=m['M'],m['B']
    for i in range(4):
      for b in range(3):
       for j in range(4):
        for k in range(4):P[3*i+b,3*k+(b+J[i,j])%3]+=M[i,j]*B[j,k]
    p0=np.kron(m['pi'],q);p1=p0@P;p2=p1@P;nu=((1-l)*(p1+l*p2)).reshape(4,3)
    # A1, A2 via discrete modulo-three trajectory, independent of closed form.
    blank=np.kron(m['pi'],[1,0,0]);A1=(blank@P).reshape(4,3)[:,1:].sum();A2=(blank@P@P).reshape(4,3)[:,1:].sum()
    Qlo=E*(1-3*e)*(1-l)**2*(A1+l*A2);noise=0.
    for r in range(3):
      K=np.array([[(1-l)*q[(k-j)%3]+l*int(k==(r+j)%3) for k in range(3)]for j in range(3)])
      f=np.linalg.solve(K,[0,1,-1]);vv=K@(f*f)-np.array([0,1,1]);noise+=sum(nu[i,r]*M[i,j]*vv[J[i,j]%3] for i in range(4) for j in range(4))
    T=x+y+.2+4*np.pi/30+E+(np.pi/2-w)/5;mu=m['mu'];v=finiteV(m,N)/N
    U=(mu-Qlo-AUX)/T+.0570845*(6.25*mu*mu-v-noise)
    exact=(mu-E*(1-3*e)*(1-l)*geometric(m,l)-AUX)/T+.0570845*(6.25*mu*mu-v-cal(m,e,l)[1])
    worst=max(worst,max(lo-U,U-hi,0));min_gap=min(min_gap,U-exact);max_gap=max(max_gap,U-exact)
assert worst<1e-12 and min_gap>-1e-12
out=dict(status='PASS',cases=len(points),max_interval_outside_residual=worst,min_envelope_minus_exact=min_gap,max_envelope_minus_exact=max_gap,scope='Floating-point independent matrix diagnostic, not global interval proof')
Path('audit_point_envelope_r08.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
