"""R4 exact rational certificates; Python standard library, no external solver.
All parameters synthetic unless explicitly labelled. See manuscript R4 for proofs."""
from fractions import Fraction as F
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from math import isqrt
from pathlib import Path
import json, sys

def dec(x, up=True, digits=15):
    with localcontext() as c:
        c.prec=digits;c.rounding=ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(x.numerator)/Decimal(x.denominator))
def up_sqrt(x, digs=24):
    d=10**digs; n=isqrt(x.numerator*d*d//x.denominator)+1
    assert F(n*n,d*d)>=x
    return F(n,d)
def interval(l,u):
    assert l<=u
    return {'lower_rational':str(l),'upper_rational':str(u),'lower_decimal':dec(l,False),'upper_decimal':dec(u)}
# Known elementary pi bracket (can also be established by alternating arctan series).
def atan_bracket(x,M):
    s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(M)),F(0))
    t=s+(-1)**M*x**(2*M+1)/F(2*M+1)
    return min(s,t),max(s,t)
a0,a1=atan_bracket(F(1,5),32); b0,b1=atan_bracket(F(1,239),12)
piL=F(314159265358979323846,10**20); piU=piL+F(1,10**20)
assert piL<16*a0-4*b1<16*a1-4*b0<piU
# Closed bus optimizer on T=pi, Omega=2, a=1/4. Exact diagonal forms.
O=F(2);a=F(1,4);B=O*O+a*a
K=256

def p(k):return F(k*k)*((B-k*k)**2+4*a*a*k*k)/O**2
def q(k):return (B-k*k)/O
def d(k):return q(k)/p(k)
def v2(k):return F(k*k)/p(k)

def bracket(j):
    pos=d(j)
    assert pos>0 and d(j+2)<0
    terms=[(v2(k),d(k)) for k in range(j+2,K+1,2)]
    # F_K is monotonically increasing. Full F in [F_K-tail,F_K].
    def sign(l,upper):
        val=v2(j)/(pos-l)-sum((w/(l-z) for w,z in terms),F(0))
        if upper:val-=4*O**2/(3*K**3*l)
        return val
    # lower bracket of truncated root, upper bracket of conservative root.
    roots=[]
    for upper in (False,True):
        lo=F(0);hi=pos
        for _ in range(38):
            mid=(lo+hi)/2
            if sign(mid,upper)>0:hi=mid
            else:lo=mid
        roots.append((lo,hi))
    lo,hi=roots[0][0],roots[1][1]
    assert lo>0 and sign(lo,False)<=0 and sign(hi,True)>0
    return lo,hi
odd=bracket(1);even=bracket(2)
assert odd[1]<even[0] or even[1]<odd[0]
L=max(odd[0],even[0]);U=max(odd[1],even[1]);PL=piL/(2*U);PU=piU/(2*L)
peak=up_sqrt(piU*PU/4)
# Derivative uniform bound from optimal eigenvector. In unnormalized sine coordinates:
# c_k = A k/(q_k-lambda p_k), and (T/2)*sum p_k c_k^2=P.
# |A| <= sqrt(2P/(T p_j)) |q_j-lambda p_j|/j.
j=1 if odd[0]>even[1] else 2
Ab=up_sqrt(2*PU/(piL*p(j)))*(q(j)-L*p(j))/j
# For k>=4, |q-lambda p| >= L p >= L*k^6/(4*O^2).
# |(Lx)'/O| <= sum |c_k| k*(|B-k^2|+2*a*k)/O.
# k>=4: |B-k^2|<=k^2, 2*a*k<=k^2, so tail <=8*O*Ab/L sum 1/k^2.
slew=F(0)
for k in range(j,K+1,2):
    den=q(k)-U*p(k) if k==j else L*p(k)-q(k)
    assert den>0
    slew+=Ab*k*k*(abs(B-k*k)+2*a*k)/(O*den)
slew+=8*O*Ab/(L*K)
# feasible bounds selected after certificate; no claim of active-bound optimization.
assert peak<10 and slew<100
# R3 sin^4 witness on same interval: w=2, I_l/T rational.
I0=F(35,128);I1=F(5,32)*4;I2=F(1,4)*16;I3=F(5,8)*64
A2=O/(2*(B*I0-I1))
Pfactor=A2*(I3+2*(a*a-O*O)*I2+B*B*I1)/O**2
assert piL*Pfactor>PU
bus={'T':'pi (dimensionless)','Omega':str(O),'gamma_m':str(2*a),'K':K,'odd_lambda':interval(*odd),'even_lambda':interval(*even),'winning_parity':j,'lambda_max':interval(L,U),'P_min':interval(PL,PU),'peak_force_upper':dec(peak),'slew_upper':dec(slew),'imposed_force_cap':10,'imposed_slew_cap':100,'sin4_P':interval(piL*Pfactor,piU*Pfactor),'relative_work_saving_lower':dec(1-PU/(piL*Pfactor),False)}
# Robust finite-duration spin/photon reflection. kappa=1 normalized; C is not independently varied.
# pulse u=sqrt(2/T)sin(pi*t/T) on [0,T], rms angular detuning <= piU/T.
etaL=F(99999,100000);gammaU=F(1,10000);g2L=F(1);bias=F(1,10000);T=F(100000);band=F(1,5)
sig=piU/T; rms=sig+bias; det=band+bias
# |z_c z_a| <= (1/2+det)*(gammaU/2+det) <= rho*g^2
rho=(F(1,2)+det)*(gammaU/2+det)/g2L; assert rho<1
pTail=sig**2/band**2
# Minkowski on the band; outside passive amplitude difference <=2, real mismatch <=2.
eD=2*(1-etaL)+4*rms
eB=(gammaU/2+rms)/((1-rho)*g2L)
amp=up_sqrt(max(eD,eB)**2+4*pTail)
dD=2*(1-etaL)+8*rms**2+2*pTail
dB=(F(1,2)*(gammaU**2/4+rms**2)/g2L**2+gammaU/(2*g2L))/(1-rho)**2+2*pTail
D=max(dD,dB)
# survival >=1-2D; half diamond <= ||v-ideal|| + leakage/2 <= amp+D.
err=amp+D
assert 3*err<F(1,100)
# For gamma >= 1/20000, guard 2e6 yields residual amplitude < 2^-50.
guard_err=2*F(1,2**50)+F(1,2**100)
assert 3*guard_err<F(1,10**14)
assert 3*(err+guard_err)<F(1,100)
# Exactly evaluated monochromatic minimax at representative C (not experimental prediction).
res=[]
for C in (12,100,1000,40000):
    C=F(C);opt=1-(C/(C+2))**2
    res.append({'C':int(C),'eta_opt':str((C+1)/(C+2)),'exact_half_diamond':str(opt),'decimal':dec(opt)})
spin={'kappa_normalized':1,'eta_lower':str(etaL),'gamma_upper':str(gammaU),'g_squared_lower':str(g2L),'bias_upper':str(bias),'pulse_duration_kappa_T':int(T),'band':str(band),'tail_probability_upper':dec(pTail),'amplitude_error_upper':dec(amp),'real_overlap_deficit_upper':dec(D),'single_gate_survival_lower':dec(1-2*D,False),'single_gate_half_diamond_upper':dec(err),'three_gate_half_diamond_upper':dec(3*err),'three_gate_target_probability_lower':dec(1-3*err,False),'guard_duration_kappa_tau':2000000,'three_flagged_reset_error_upper':dec(3*guard_err),'three_gate_with_idealized_reset_error_upper':dec(3*(err+guard_err)),'resonance_minimax':res}
# Verify ancilla CNOT(first photon->spin), CZ(spin,second photon), CNOT(first->spin).
truth=[]
for x in (0,1):
 for y in (0,1):
    s=0;s^=x;phase=(-1)**(s*y);s^=x
    assert s==0 and phase==(-1)**(x*y)
    truth.append({'x':x,'y':y,'spin_final':s,'phase':phase})
# Passive finite-port certificate example from rational operator-norm input bounds.
# ||S-S0|| <= 2 eC(2c0+eC)/m + 4 c0^2 eA/(m*m0)
# using m,m0 bounds on C^*C and C0^*C0.
m=F(1,2);m0=F(1,2);c0=F(1);ec=F(1,1000000);eh=F(1,1000000)
ea=eh+(2*c0+ec)*ec/2
ss=2*ec*(2*c0+ec)/m+4*c0*c0*ea/(m*m0)
result={'python':sys.version,'method':'exact fractions, integer square-root upper bounds, directed decimal output; no physical simulation','bus_global_optimum':bus,'spin_photon':spin,'ancilla_truth_table':truth,'port_example':{'m':str(m),'m0':str(m0),'C0_norm_upper':str(c0),'delta_C':str(ec),'delta_H':str(eh),'scattering_norm_upper':dec(ss)},'status':'PASS for the stated model certificates; full hardware NOT CLOSED'}
print(json.dumps(result,indent=2))
