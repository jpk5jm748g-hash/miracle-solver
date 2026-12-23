"""R04 analytical certificate and reproducible synthetic flag estimates; no external solver."""
from pathlib import Path
from fractions import Fraction as Q
import csv,json,math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; F=ROOT/'figures'
# Independent exact arithmetic for correlated-replacer comb (diagonal unnormalized Choi).
from itertools import product
C={w:Q(int(w[0]==w[2]),2) for w in product(range(2),repeat=4)}
assert min(C.values())==0 and sum(C.values())==4
for b,i,j in product(range(2),repeat=3): assert sum(C[b,i,c,j] for c in range(2))==Q(1,2)
# Pauli error correction with and without an accessible flag; arbitrary CPTP decoder is bounded by theorem.
P=[[Q(7,10),Q(1,10),Q(1,10),Q(1,10)],[Q(1,10),Q(7,10),Q(1,10),Q(1,10)]]
flag=sum(max(p) for p in P)/2; blind=max(sum(p[j] for p in P)/2 for j in range(4))
assert flag==Q(7,10) and blind==Q(2,5)
# Robust X/Z errors with unknown branch: probabilities for X and Z exchange across scenarios.
# Equal random inverse is primal; equally weighted scenarios is matching dual upper bound.
for a in [Q(k,100) for k in range(101)]:
    vals=[Q(9,10)*a+Q(1,10)*(1-a),Q(1,10)*a+Q(9,10)*(1-a)]
    assert min(vals)<=Q(1,2)
assert min([Q(9,10)*Q(1,2)+Q(1,10)*Q(1,2)]*2)==Q(1,2)
rows=[]
for d in [2,3,4,8]:
    for j in range(101):
        r=Q(j,100); f=r+(1-r)/d**2
        assert Q(1,d*d)<=f<=1
        rows.append([d,str(r),str(f),float(f)])
with (D/'r04_retention_exact.csv').open('w',newline='') as f:
    w=csv.writer(f); w.writerow(['dimension','retention_r','optimal_entanglement_fidelity_exact','decimal']);w.writerows(rows)
# High-dimensional direct flags, empirical frequency estimator and simultaneous McDiarmid bound.
rng=np.random.default_rng(20261128); est=[]; total=0
for m in [8,32,128,512]:
    p=np.arange(1,m+1,dtype=float);p/=p.sum()
    for n in [1000,10000,100000]:
        count=rng.multinomial(n,p); total+=n; ph=count/n
        tv=.5*np.abs(ph-p).sum(); mean_bound=.5*math.sqrt((m-1)/n)
        # 12 tests, each failure <= .01/12, union bound.
        high=min(1,mean_bound+math.sqrt(math.log(1200)/(2*n)))
        for i in range(m): est.append([m,n,i,int(count[i]),p[i],ph[i],tv,high])
with (D/'r04_flag_counts.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['m','shots','flag','count','true_probability','empirical_probability','tv_error','simultaneous_99pct_upper']);w.writerows(est)
# Figures are display-only; certificates are rational / analytical.
fig,ax=plt.subplots(figsize=(6.6,3.5));t=np.linspace(0,4,401)
for d in [2,3,4,8]: ax.plot(t,np.exp(-t)+(1-np.exp(-t))/d**2,label=f'd={d}')
ax.set(xlabel=r'Storage duration $t/\tau$',ylabel=r'Optimal entanglement fidelity $F_e$',ylim=(0,1.04));ax.grid(alpha=.2);ax.legend(ncol=2);fig.tight_layout();fig.savefig(F/'r04_retention.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.6,3.5));ns=np.logspace(2,6,300)
for m in [8,32,128,512]: ax.loglog(ns,.5*np.sqrt((m-1)/ns),label=f'm={m}')
ax.set(xlabel='Independent flag observations',ylabel='Expected TV upper bound');ax.grid(alpha=.2,which='both');ax.legend(ncol=2);fig.tight_layout();fig.savefig(F/'r04_learning.pdf');plt.close(fig)
summary={'flagged_fidelity_exact':str(flag),'blind_fidelity_exact':str(blind),'robust_XZ_optimum_exact':'1/2','comb_trace_exact':str(sum(C.values())),'comb_min_exact':str(min(C.values())),'causality_residual_exact':0,'conditional_memory_distance_exact':1,'retention_cases':len(rows),'new_synthetic_shots':total,'cumulative_synthetic_shots':701500+total,'flag_designs':12,'confidence':.99,'all_observed_errors_inside_bounds':all(row[-2]<=row[-1] for row in est)}
(D/'r04_exact_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
