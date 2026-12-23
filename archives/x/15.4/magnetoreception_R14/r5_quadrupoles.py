"""Full 3456-dimensional quadrupole sensitivity; declared, not measured Q.
Frequencies rad/us, B mT, time us."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='4'
import numpy as np
import r4_full_spin as r4
import r3_spin as r3
from threadpoolctl import threadpool_limits
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent
original=r4.radical
strength={'N5':0.8,'N10':-0.5,'N1':1.2}
axes={'N5':(0,0,1),'N10':(1,0,1),'N1':(1,1,1)}
def quadrupole(rows,b,scale):
    h,S=original(rows,b,scale)
    dims=[2]+[int(2*x[1]+1) for x in rows]
    for j,row in enumerate(rows):
        name,sp=row[:2]
        if sp==1:
            u=np.array(axes[name],float);u/=np.linalg.norm(u)
            I=np.einsum('i,ijk->jk',u,r3.spin(1));q=strength[name]
            h+=r3.embed(q*(I@I-2*np.eye(3)/3),j+1,dims)
    return h,S

def main():
    r4.radical=quadrupole
    out=[]; checks=[]
    with threadpool_limits(limits=4):
        for theta in (0,90):
            rows,chk=r4.run_pair(r3.A,r3.B,.05*r3.direction(theta));checks.append(chk)
            out.extend([[theta,*row] for row in rows]);print(theta,rows,flush=True)
            np.savetxt(ROOT/'r5_quadrupoles.csv',out,delimiter=',',header='theta_deg,gamma_per_us,switch_rate_per_us,singlet_yield,pre_integral,post_integral',comments='')
    a=np.array(out);old=np.loadtxt(ROOT/'r4_full_spin.csv',delimiter=',',skiprows=1)
    assert np.allclose(a[:,:3],old[:,:3]);c=a[6:,3]-a[:6,3];c0=old[6:,3]-old[:6,3]
    result=dict(checks=checks,axes=axes,strength_rad_us=strength,contrast_with_Q=c.tolist(),contrast_without_Q=c0.tolist(),max_yield_difference=float(max(abs(a[:,3]-old[:,3]))),max_contrast_difference=float(max(abs(c-c0))))
    (ROOT/'r5_quadrupoles.json').write_text(json.dumps(result,indent=2)+'\n'); print(result,flush=True)
if __name__=='__main__':main()
