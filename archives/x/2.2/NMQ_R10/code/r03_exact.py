"""R03: exact rational control and testing certificates; synthetic Fourier data.
No external optimizer. Run with Python 3, numpy, matplotlib. All score bounds
use Fraction, not the floating-point plot or reported decimal rounding.
"""
from fractions import Fraction as Q
from math import comb, factorial, ceil, floor, sqrt, exp, pi
from pathlib import Path
import json,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]; D=R/'data'; G=R/'figures'
D.mkdir(exist_ok=True); G.mkdir(exist_ok=True)
# Simple hypothesis minimax error: randomized majority, reflected hypotheses.
def risk(n):
    den=5**n; tail=sum(comb(n,k)*2**k*3**(n-k) for k in range(n//2+1,n+1))
    return Q(tail,den)+(Q(comb(n,n//2)*2**(n//2)*3**(n//2),2*den) if n%2==0 else Q(0))
n=next(n for n in range(1,500) if risk(n)<=Q(1,20)); assert n==67 and risk(n-1)>Q(1,20)
assert sum(Q(8**k,factorial(k)) for k in range(21))>2000 # e^8>2000
rng=np.random.default_rng(20261128)
# Exact confidence family: Bernoulli p=1/(1+r), with true r=1/2.
# N eps^2=4, failure <0.001 per predeclared design, all three <0.003.
lam=Q(1,20); mu=Q(1,1000000); nu=Q(1,50); scale=10**12; NGRID=2000

def cos_bounds(x):
    assert 0<=x<=1
    s=sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(9)),Q(0))
    return s-x**18/factorial(18),s

def fid(r,c):
    # C=Re (1-r)/(1-r exp(ix)); F=(1+C)/2.
    return (1+(1-r)*(1-r*c)/(1-2*r*c+r*r))/2

def outward(q):return floor(q*scale),ceil(q*scale)

designs=[]; gridrows=[]; curves=[]
for shots,eps in [(2500,Q(1,25)),(10000,Q(1,50)),(40000,Q(1,100))]:
    count=int(rng.binomial(shots,2/3)); ph=Q(count,shots); plo=ph-eps; phi=ph+eps
    assert Q(1,2)<plo<phi<1
    rl=1/phi-1; rh=1/plo-1; assert rl<=Q(1,2)<=rh
    const=mu*shots+nu*(rh-rl)
    # monotonicity r, cos established in manuscript. all other harmonics dominated.
    # |J''| <= E[n^2]/2 + 2 lam. Linear interpolation error M h^2/8.
    M=rh*(1+rh)/(2*(1-rh)**2)+2*lam
    interp=M/(8*NGRID*NGRID)
    rows=[]
    for j in range(NGRID+1):
        a=-1+Q(j,NGRID); cl,ch=cos_bounds(1+a)
        f0,f1=fid(rh,cl),fid(rh,ch); f0=max(Q(0),f0); f1=min(Q(1),f1)
        cost=lam*a*a+const; l=floor((f0-cost)*scale); u=ceil((f1-cost)*scale)
        rows.append((l,u,j,f0,f1))
        gridrows.append([shots,j,str(a),l,u])
    best=max(rows,key=lambda v:v[0]); high=Q(max(x[1] for x in rows),scale)+interp
    low=Q(best[0],scale); assert low<=high
    a=-1+Q(best[2],NGRID)
    rec=dict(shots=shots,count=count,eps=str(eps),r_lower=str(rl),r_upper=str(rh),
        r_lower_decimal=float(rl),r_upper_decimal=float(rh),a=str(a),a_decimal=float(a),
        fidelity_lower=float(best[3]),fidelity_upper=float(best[4]),energy_J=float(a*a)*1e-12,
        objective_lower=str(low),objective_upper=str(high),lower=float(low),upper=float(high),
        gap=float(high-low),interp=float(interp),perfect_objective=float(1-lam-const),
        cutoff_30_tail=float(rh**30))
    designs.append(rec);curves.append((shots,np.array([float(Q(x[0],scale)) for x in rows])))
selected=max(designs,key=lambda x:Q(x['objective_lower'])); upper=max(Q(x['objective_upper']) for x in designs); gap=upper-Q(selected['objective_lower'])
assert gap < Q(1,10**6)
# Nonparametric symmetric integer bath reconstruction: modulo 17 aliasing.
# χ(θ)=Re geometric characteristic. χ(0)=1 exactly. Independent 16*10000 shots.
M=17; K=8; shots=10000; eps=.02; theta=2*pi*np.arange(M)/M; r=.5
chi=((1-r)/(1-r*np.exp(1j*theta))).real; p=(1+chi)/2
counts=np.r_[shots,rng.binomial(shots,p[1:])]; est=2*counts/shots-1
# enforce symmetry (orthogonal projection), inverse DFT is real, mass exactly 1 in exact math
sym=(est+est[(-np.arange(M))%M])/2; raw=np.fft.ifft(sym).real
clip=np.maximum(raw,0); reconstructed=clip/clip.sum()
# exact alias probabilities by residue: n=0 once; n>0 symmetric labels.
alias=np.zeros(M)
for j in range(M):
    plus=(1-r)*r**(j if j else M)/(1-r**M)
    neg=(1-r)*r**((M-j) if j else M)/(1-r**M)
    alias[j]=(plus+neg)/2+(1-r if j==0 else 0)
assert abs(alias.sum()-1)<1e-14
actual_tv=.5*np.sum(abs(reconstructed-alias)); tv_bound=2*eps*sqrt(M); tail=r**(K+1)
assert actual_tv<=tv_bound
# 16 failure terms < .016 via exact e^8>2000.
with (D/'r03_fourier_counts.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['phase_index','phase_rad','shots','plus_count','truth_probability','symmetrized_characteristic']);w.writerows(zip(range(M),theta,[0]+[shots]*(M-1),[0]+list(counts[1:]),p,sym))
with (D/'r03_fourier_weights.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['signed_integer_representative','alias_truth','raw','simplex_estimate']);w.writerows(zip([j if j<=K else j-M for j in range(M)],alias,raw,reconstructed))
with (D/'r03_control_certificate.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['shots','grid_index','a','lower_scaled_1e12','upper_scaled_1e12']);w.writerows(gridrows)
summary=dict(hypotheses={'minimum_shots':n,'risk_66':float(risk(66)),'risk_67':float(risk(67)),'risk_66_exact':str(risk(66)),'risk_67_exact':str(risk(67))},designs=designs,selected=selected,global_upper=str(upper),global_gap=float(gap),grid_points=len(gridrows),calibration_shots=52500,fourier_shots=160000,total_new_shots=212500,confidence_joint_lower=.981,alias={'M':M,'K':K,'tv_empirical':float(actual_tv),'tv_bound':tv_bound,'true_tail':tail,'true_lift_tv_bound':tv_bound+tail,'calibrated_tail_upper':selected['r_upper_decimal']**(K+1),'calibrated_lift_tv_bound':tv_bound+selected['r_upper_decimal']**(K+1),'confidence_lower':.984})
(D/'r03_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
fig,ax=plt.subplots(figsize=(6.3,3.3)); a=np.linspace(-1,0,NGRID+1)
for shots,v in curves:ax.plot(a,v,label=f'{shots:,} calibration shots')
ax.axvline(selected['a_decimal'],ls='--',lw=.9,color='black',label='Certified grid selection');ax.set(xlabel='First cosine coefficient',ylabel='Robust joint score');ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(G/'r03_joint_score.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.3,3.3)); j=np.arange(-K,K+1); ids=j%M;ax.bar(j-.18,alias[ids],.36,label='Exact aliased weights');ax.bar(j+.18,reconstructed[ids],.36,label='Synthetic estimate');ax.set(xlabel='Signed bath label',ylabel='Probability');ax.legend(fontsize=8);ax.grid(axis='y',alpha=.2);fig.tight_layout();fig.savefig(G/'r03_fourier.pdf');plt.close(fig)
