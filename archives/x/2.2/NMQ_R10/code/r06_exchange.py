"""Integer-grid interval proof for a two-knot finite-slew memory transfer.
All decisions and bounds are integer/Fraction; NumPy int64 is the integer engine.
"""
from fractions import Fraction as F
from pathlib import Path
import numpy as np, json
ROOT=Path(__file__).resolve().parents[1]
Q=2**30; M=64; L=3*M; budget=F(43,10)
assert F(L*34,Q) < F(1,2)
e_propagator=F(2*L*34,Q)+F(11,30*M*M)
e_fidelity=2*e_propagator
FD=4*Q*Q
def ceilfrac(x): return -(-x.numerator//x.denominator)
ERR=ceilfrac(e_fidelity*FD)

def energy_ok(a,b,k):
    return 10*(2*a*a+a*b+2*b*b)<=129*k*k

def transfer(a,b,k,det_num):
    n=len(a); w=np.full(n,Q,dtype=np.int64); x=np.zeros(n,dtype=np.int64); y=x.copy(); z=x.copy()
    Z=(det_num*Q)//(5*2*M)
    for left,right in ((0,a),(a,b),(b,0)):
        for j in range(M):
            un=(2*M-2*j-1)*left+(2*j+1)*right
            X=(un*Q)//(4*M*M*k)
            t=(X*X+Z*Z)//Q
            t2=(t*t)//Q; t3=(t2*t)//Q
            C=Q-t//2+t2//24-t3//720
            S=Q-t//6+t2//120-t3//5040
            X=(X*S)//Q; ZZ=(Z*S)//Q
            w,x,y,z=((C*w-X*x-ZZ*z)//Q,
                      (C*x+X*w-ZZ*y)//Q,
                      (C*y+ZZ*x-X*z)//Q,
                      (C*z+ZZ*w+X*y)//Q)
    assert all(np.max(np.abs(v)) <= Q+100000 for v in (w,x,y,z))
    return (Q+x)**2+y*y

def run():
    k=16
    a,b=np.meshgrid(np.arange(2*k,dtype=np.int64),np.arange(2*k,dtype=np.int64),indexing='ij'); a=a.ravel(); b=b.ravel()
    best=-1; best_pt=None; trace=[]; total=0
    while True:
        ok=energy_ok(a,b,k);a,b=a[ok],b[ok]
        vals=np.minimum(transfer(a,b,k,0),transfer(a,b,k,3))
        total+=len(a)
        j=int(np.argmax(vals)); score=int(vals[j]); lb=score-ERR
        if lb>best:
            best=lb; best_pt=(int(a[j]),int(b[j]),k,score)
        up=vals+ERR+ceilfrac(F(FD,k))
        ub=max(best,int(np.max(up)))
        keep=up>=best
        trace.append(dict(k=k,feasible_cells=len(a),surviving_cells=int(np.sum(keep)),lower=str(F(best,FD)),upper=str(F(ub,FD)),gap=float(F(ub-best,FD))))
        print(trace[-1],flush=True)
        if k>=2048 or ub-best<=ceilfrac(F(FD,1000)):break
        a,b=a[keep]*2,b[keep]*2
        a,b=np.concatenate([a,a+1,a,a+1]),np.concatenate([b,b,b+1,b+1]);k*=2
    aa,bb,kk,score=best_pt
    a0,b0=F(aa,kk),F(bb,kk)
    E=(2*a0*a0+a0*b0+2*b0*b0)/3
    assert E<=budget
    fvals=[F(int(transfer(np.array([aa],dtype=np.int64),np.array([bb],dtype=np.int64),kk,d)[0]),FD) for d in (0,3)]
    out=dict(fixed_scale=Q,midpoints_per_segment=M,propagator_error=str(e_propagator),fidelity_error=str(e_fidelity),total_feasible_cells=total,chosen_a=str(a0),chosen_b=str(b0),energy_dimensionless=str(E),energy_pJ=str(E/25),energy_pJ_decimal=float(E/25),peak_voltage_V=float(max(a0,b0)/100),max_slew_V_per_s=float(max(a0,abs(a0-b0),b0)*500000),scenario_fidelity_estimates=[float(x) for x in fvals],certified_lower=str(F(best,FD)),certified_upper=str(F(ub,FD)),lower=float(F(best,FD)),upper=float(F(ub,FD)),gap=float(F(ub-best,FD)),levels=trace,scope='All piecewise linear two-knot exchange waveforms under the declared nonnegative amplitude and load constraints; two detuning scenarios, no hardware data')
    (ROOT/'data/r06_exchange_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='levels'},indent=2),flush=True)
if __name__=='__main__':run()
