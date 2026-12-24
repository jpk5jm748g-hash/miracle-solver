"""Rational all-waveform outer bound and fixed-point feasible propagation.
All certification decisions use Python integers/Fraction, not the candidate optimizer.
"""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import json, csv
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'
Q=10**10
N_A=256; N_X=128; Amax=F(16571,5000); Emax=F(43,10)
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def sqrt_floor(x):return isqrt(floor(x))
def cos_bounds(t):
    # alternating from the second term onward for t<=5/3
    assert 0<=t<=F(5,3)
    lo=sum((-1)**j*t**(2*j)/factorial(2*j) for j in range(6))
    hi=lo+t**12/factorial(12)
    return floor(Q*lo),ceil(Q*hi)
def cost_lower(g, c, lam):
    # integers g,c represent lower nonnegative g and upper positive velocity cap, scaled by Q
    p,d=lam.numerator,lam.denominator
    if c==0: assert g==0;return 0
    if g*d*Q >= p*c*c:
        return (Q*g*d+p*c*c)//(c*d)
    return 2*isqrt((p*g*Q)//d)

def upper():
    # Area bound from R07 pointwise projection (also independently rechecked).
    c=F(73,50); assert c*3-c*c/2==Amax and c*c*3-F(2,3)*c**3>Emax
    lambdas=[F(0),F(1,8),F(1,4),F(1,3),F(3,8),F(1,2)]
    rows=[]
    for i in range(N_A):
        a=Amax*i/N_A;b=Amax*(i+1)/N_A
        baselo=cos_bounds(b/2)[0]; basehi=cos_bounds(a/2)[1]
        sums=[0]*len(lambdas)
        for j in range(N_X):
            x0=F(j,2*N_X); x1=F(j+1,2*N_X)
            g=max(0,cos_bounds(b*(F(1,2)-x0))[0]-basehi)
            cap=min(2*Q,sqrt_floor(4*Q*Q*b*x1)+1)
            for k,lam in enumerate(lambdas): sums[k]+=cost_lower(g,cap,lam)
        values=[F(3*baselo,Q)+a*F(total,Q*N_X)-lam*Emax for total,lam in zip(sums,lambdas)]
        k=max(range(len(values)),key=values.__getitem__); I=values[k]
        # absolute sum of higher odd Dyson orders, exact positive tail
        b0=F(9,10); tail=sum(b0**j/factorial(j) for j in (3,5,7,9))+(b0**11/factorial(11))/(1-b0*b0/F(156))
        z=max(F(0),F(3,10)*I-tail); assert z<1
        # tighter sqrt enclosure using integer arithmetic
        sqrt_hi=F(sqrt_floor((1-z*z)*Q*Q)+1,Q)
        fhi=min(F(1),(1+sqrt_hi)**2/4)
        # also the zero-detuning exact area fidelity, upper via cosine/sine monotonicity not needed here
        rows.append((a,b,lambdas[k],I,z,fhi))
    with (DATA/'r08_area_bound.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['area_lo','area_hi','lambda','I_lower','z_lower','fidelity_upper']);w.writerows([[str(v) for v in row] for row in rows])
    worst=max(rows,key=lambda row:row[-1])
    return worst,rows

# Fixed-point multiplication and explicit polynomial errors as in R06/R07;
# per-step error is conservatively enlarged to 64/Qp.
Qp=2**48

def candidate(k,sub=128):
    n=len(k)-1;h=F(3,n);dt=h/sub;N=n*sub
    energy=sum(h*(a*a+a*b+b*b)/3 for a,b in zip(k,k[1:]))
    assert k[0]==k[-1]==0 and all(0<=u<=2 for u in k) and all(abs(b-a)<=2*h for a,b in zip(k,k[1:])) and energy<=Emax
    def fixed(x):return floor(x*Qp)
    estimates=[]
    for delta in (F(0),F(3,5)):
        w,x,y,z=Qp,0,0,0; Z=fixed(delta*dt/2)
        for a,b in zip(k,k[1:]):
            for j in range(sub):
                u=a+(b-a)*F(2*j+1,2*sub); X=fixed(u*dt/2)
                r=(X*X+Z*Z)//Qp;r2=r*r//Qp;r3=r2*r//Qp
                C=Qp-r//2+r2//24-r3//720;B=Qp-r//6+r2//120-r3//5040
                X=X*B//Qp;ZZ=Z*B//Qp
                w,x,y,z=((C*w-X*x-ZZ*z)//Qp,(C*x+X*w-ZZ*y)//Qp,(C*y+ZZ*x-X*z)//Qp,(C*z+ZZ*w+X*y)//Qp)
        estimates.append(F((Qp+x)**2+y*y,4*Qp*Qp))
    assert F(11,10)*dt<F(1,128) and F(1,128)**8/factorial(8)<F(1,Qp) and F(64*N,Qp)<F(1,2)
    # For affine subcells with slope m: midpoint Duhamel local <=(11/10)|m|dt^3/12.
    # Integrate total variation over knots (no assumption of unimodality).
    variation=sum(abs(a-b) for a,b in zip(k,k[1:]))
    err_prop=F(128*N,Qp)+F(11,120)*variation*dt*dt
    err=2*err_prop
    return {'segments':n,'knots':[str(u) for u in k],'midpoint_steps_each':N,'energy_exact':str(energy),'energy_pJ':float(energy/25),'scenario_estimates':list(map(float,estimates)),'error_exact':str(err),'lower_exact':str(min(estimates)-err),'lower':float(min(estimates)-err),'max_slew_V_per_s':float(max(abs(b-a)/h for a,b in zip(k,k[1:]))*500000)}

def run():
    worst,rows=upper(); hi=worst[-1]; cs=json.loads((DATA/'r08_candidates.json').read_text()); vals=[candidate([F(v,c['den']) for v in c['numerators']]) for c in cs]; best=max(vals,key=lambda v:v['lower'])
    old=json.loads((DATA/'r07_full_waveform_certificate.json').read_text());assert F(best['lower_exact'])>F(old['lower_exact']) and hi<F(old['upper_exact'])
    out={'scope':'R07 full class, unchanged detunings, amplitude, slew, energy, endpoints and duration; upper for every admissible waveform, lower from executed exact feasible candidate, not exact maximum','area_cells':N_A,'phase_cells_per_area':N_X,'dual_choices':6,'worst_area_cell':[str(v) for v in worst[:2]],'worst_lambda':str(worst[2]),'worst_I_lower':str(worst[3]),'worst_z_lower':str(worst[4]),'upper_exact':str(hi),'upper':float(hi),'best':best,'candidate_certificates':vals,'gap':float(hi-F(best['lower_exact']))}
    (DATA/'r08_exchange_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k not in ['candidate_certificates','best']},indent=2));print({k:v for k,v in best.items() if k!='knots'})
if __name__=='__main__':run()
