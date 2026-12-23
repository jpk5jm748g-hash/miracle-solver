"""Exact Taylor/Laplace enclosures for the unmodified dyadic target.
R8 verified auxiliary HS norm bounds are used with exact perturbations.
No extrapolation of this finite-spin proxy to real ultrashort molecular physics.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
from r9_exact_moments import G
H,D,W,d,Z,P2,Id,js,M,_=G
J=json.load(open('r9_exact_moments.json'));ds=[F(*x) for x in J['moment_differences_exact']];assert J['M_trace_norm']==M and J['D']==D
# Sparse exact difference, per-state row norms and [Delta H, P] norms.
p2=[]
for i in range(d):
    p2.append({int(j):int(v) for j,v in zip(P2[0].indices[P2[0].indptr[i]:P2[0].indptr[i+1]],P2[0].data[P2[0].indptr[i]:P2[0].indptr[i+1]])})
assert P2[1].nnz==0

def sub(a,b):return {j:tuple(x-y for x,y in zip(a.get(j,(0,0)),b.get(j,(0,0)))) for j in a.keys()|b.keys()}
def rn(row):return sum(abs(x)+abs(y) for x,y in row.values())
hn=[];cn=[]
for a,b in zip(*H):
    h=[sub(y,x) for x,y in zip(a,b)];hn.append(F(max(map(rn,h)),D));cm=0
    for i,row in enumerate(h):
        u={}
        def acc(j,x,y):
            old=u.get(j,(0,0));u[j]=(old[0]+x,old[1]+y)
        for j,(x,y) in row.items():
            for k,v in p2[j].items():acc(k,v*x,v*y)
        for j,v in p2[i].items():
            for k,(x,y) in h[j].items():acc(k,-v*x,-v*y)
        cm=max(cm,rn(u))
    cn.append(F(cm,2*D))
delta=2*max(hn)
# Norms in weighted Hilbert-Schmidt block spaces; stationary pi=(3/11,8/11).
# Forward norm <=2 * unweighted norm; dual <= unweighted norm.
# sqrt(d) <=59. The commutator row l1 norm bounds each row l2 norm.
drho=2*59*cn[0]/Z;dF=59*(F(6,5)*cn[0]+F(9,10)*cn[1]);
X=[];Y=[]
for theta in (0,90):
    q=json.load(open(f'r8_moments_{theta}.json'));er=2*F(*q['h_error']);xr=[F(*v) for v in q['hs_rho']];yf=[F(*v) for v in q['hs_F']]
    def lift(v):return [v[0],v[1]+er*v[0],v[2]+er*(M*v[0]+v[1])]
    X.append([2*v for v in lift(xr)]);Y.append(lift(yf))
dX=M*drho+delta*X[0][1];dY=M*dF+delta*Y[0][1]
# g^(5)(t) = <Y1,L1 exp(tL1) X1> - <Y0,L0 exp(tL0) X0>.
# Decomposition plus Duhamel. All semigroups contract the weighted norm.
C0=dY*M*X[1][2]+Y[0][2]*delta*X[1][2]+Y[0][2]*M*dX
C1=Y[0][2]*M*delta*X[1][2]
# Taylor remainder |g(t)-sum_{j=0}^4 d_j t^j/j!| <= C0 t^5/5!+C1 t^6/6!.
def gate(T):
    z=sum(v*T**(j+1)/math.factorial(j+1) for j,v in enumerate(ds));err=C0*T**6/math.factorial(6)+C1*T**7/math.factorial(7);return z-err,z+err

def loss(ell):
    z=sum(v/ell**(j+1) for j,v in enumerate(ds));err=C0/ell**6+C1/ell**7;return z-err,z+err

def frac(v):return [v.numerator,v.denominator]
def report(x,y):return {'x':frac(x),'lower':frac(y[0]),'upper':frac(y[1]),'interval_float':[float(v) for v in y]}
gates=[report(t,gate(t)) for t in [F(1,10**11),F(1,10**10),F(1,10**9),F(1,10**8),F(1,10**7),F(1,5*10**6),F(1,2*10**6),F(1,10**6)]]
ls=[report(t,loss(t)) for t in map(F,[10**6,10**7,10**8,10**9,7*10**9,8*10**9,10**10,10**11])]
assert gate(F(1,10**7))[0]>0 and gate(F(1,10**11))[1]<0
assert loss(F(10**8))[0]>0 and loss(F(10**10))[1]<0
# Narrow a root bracket by rigorous enclosures (there is at least one zero, not uniqueness).
a=F(7*10**9);b=F(8*10**9);assert loss(a)[0]>0 and loss(b)[1]<0
for _ in range(60):
    c=(a+b)/2;l,u=loss(c)
    if l>0:a=c
    elif u<0:b=c
    else:break
out={'delta_L':frac(delta),'delta_L_float':float(delta),'commutator_row_bounds':[frac(v) for v in cn],'delta_initial_rho_HS':frac(drho),'delta_effect_HS':frac(dF),'X_weighted_upper':[[frac(v) for v in arr] for arr in X],'Y_weighted_upper':[[frac(v) for v in arr] for arr in Y],'C0':frac(C0),'C1':frac(C1),'C0_float':float(C0),'C1_float':float(C1),'gates':gates,'loss_rates':ls,'at_least_one_loss_zero_bracket':[frac(a),frac(b)],'at_least_one_loss_zero_float':[float(a),float(b)],'meaning':'Exact inequalities for the finite binary64-derived proxy only. No physical claim for sub-picosecond gates or extreme loss rates. Original total integral at ell=0 not certified.'}
Path('r9_gate_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print('delta',float(delta),'C0',float(C0),'C1',float(C1));print('commutator row norm',list(map(float,cn)));print('gates',[(float(F(*r['x'])),r['interval_float']) for r in gates]);print('loss rates',[(float(F(*r['x'])),r['interval_float']) for r in ls]);print('zero bracket',out['at_least_one_loss_zero_float'])
