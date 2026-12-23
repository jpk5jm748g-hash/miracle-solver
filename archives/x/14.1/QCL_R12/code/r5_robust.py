"""Exact rate-box average-reward certificate via finite-state policy improvement.
Inputs: decimal rationalization of archived Q entries, fixed optical coefficient.
Independent directed rate uncertainty is a relaxation of detailed-balance physical design.
"""
import json, numpy as np, sympy as s
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
R=lambda a:s.Rational(str(float(a)))
def solve(q,c,r,sign):
    n=len(c);c=s.Matrix([sign*x for x in c]);lo=1-r;hi=1+r
    # zero values are preserved; positive rates remain positive for r<1
    base=s.Matrix(n,n,lambda i,j:R(q[i,j]) if i!=j else 0)
    a=base.copy();seen=set()
    for it in range(100):
        Q=a-s.diag(*[sum(a[:,j]) for j in range(n)])
        A=Q.copy();A[-1,:]=s.ones(1,n);p=A.inv()*s.Matrix([0]*(n-1)+[1]);g=(c.T*p)[0]
        B=Q.T.copy();b=g*s.ones(n,1)-c;B[-1,:]=s.zeros(1,n);B[-1,-1]=1;b[-1]=0;h=B.inv()*b
        assert Q.T*h==g*s.ones(n,1)-c and Q*p==s.zeros(n,1) and sum(p)==1 and min(p)>0
        z=s.Matrix(n,n,lambda i,j:base[i,j]*(hi if h[i]>h[j] else lo) if i!=j else 0)
        Z=z-s.diag(*[sum(z[:,j]) for j in range(n)])
        slack=c+Z.T*h-g*s.ones(n,1)
        if max(slack)==0:
            assert min(slack)==0
            return dict(value=float(sign*g),exact=str(sign*g),iterations=it+1,probabilities=[str(x) for x in p],potential=[str(x) for x in h],optimal_offdiag=[[str(a[i,j]) for j in range(n)] for i in range(n)],max_slack_exact='0')
        assert min(slack)>=0
        key=tuple(z);assert key not in seen;seen.add(key);a=z
    raise RuntimeError('policy iteration limit')
def case(v):
    n=v['nstates'];q=np.zeros((n,n))
    for a,b,d,g,lf,lb,rf,rb in v['edge_table']:
        a=int(a);b=int(b)
        if a!=b:q[b,a]+=lf+rf;q[a,b]+=lb+rb
    x=v['chosen'];a,b=x['a'],x['b'];c=[s.Integer(int(j==a)-int(j==b)) for j in range(n)]
    C=R(x['sigma'])*R(1e15 if v['tag']=='midIR' else 4.5e14)/R(59.8e-9 if v['tag']=='midIR' else 27.09e-9)/100*R(v['confinement']);loss=R(v['internal_loss_cm'])+R(v['assumed_outcoupling_cm']);out=[]
    for r in map(s.Rational,['0.01','0.05','0.1','0.25','0.5']):
        lower=solve(q,c,r,-1);upper=solve(q,c,r,1);glo=C*s.Rational(lower['exact']);ghi=C*s.Rational(upper['exact']);out.append(dict(relative_radius=str(r),min=lower,max=upper,min_pair_gain=float(glo),max_pair_gain=float(ghi),loss_cm=float(loss),max_pair_margin=float(ghi-loss)))
    return dict(tag=v['tag'],T=v['T_K'],field=v.get('field_eV_nm'),states=n,pair=[a,b],baseline_inversion=x['inversion'],baseline_modal_pair_gain=float(C*R(x['inversion'])),gain_coefficient_exact=str(C),loss_exact=str(loss),base_offdiag=[[str(R(q[i,j])) for j in range(n)] for i in range(n)],results=out)
if __name__=='__main__':
    cases=json.loads((D/'r4_bias.json').read_text())+json.loads((D/'r3_opt_cases.json').read_text());rows=[]
    for v in cases:
        a=case(v);rows.append(a);print(a['tag'],a['field'],a['T'],[(z['relative_radius'],round(z['min_pair_gain'],3),round(z['max_pair_gain'],3)) for z in a['results']],flush=True)
    (D/'r5_robust.json').write_text(json.dumps(rows,indent=2))
