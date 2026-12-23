"""Exact rational checks of syndrome and block repair. No external solver."""
import itertools as it, json, platform, sys
from pathlib import Path
import sympy as s
import numpy as np
Q=s.Rational
I2=s.eye(2); I4=s.eye(4); X=s.Matrix([[0,1],[1,0]]); Z=s.diag(1,-1)
P0=s.diag(1,0); Pplus=(I2+X)/2
kron=s.kronecker_product
bits=list(it.product((0,1),repeat=6)) # logical x,y; syndrome a,b,c,d
synd=list(it.product((0,1),repeat=4)); log=list(it.product((0,1),repeat=2))
index={v:i for i,v in enumerate(bits)}
E=[(I4-kron(X,X))/2,(I4-kron(Z,I2))/2,(I4-kron(I2,Z))/2]
A=[kron(E[0],P0,P0,P0,P0),kron(E[1],Pplus,Pplus,I2,I2),kron(E[2],I2,I2,P0,Pplus)]
Aavg=sum(A,s.zeros(64))/3
# W maps unwound logical/syndrome coordinate to physical block bits.
W=s.zeros(64)
for i,(x,y,a,b,c,d) in enumerate(bits): W[index[x,x^a,x^b,y,y^c,y^d],i]=1
assert W.T*W==s.eye(64)
zero=[index[x,y,0,0,0,0] for x,y in log]
V=W[:,zero]; assert V.T*V==I4
Fj=[a.extract(zero,zero) for a in A]; F=sum(Fj,s.zeros(4))/3
assert E[0]*E[1]!=E[1]*E[0]
# Pauli symmetry: twirl independently in physical coordinates, verify sector rule.
S=[kron(Z,Z,I2,I2,I2,I2),kron(Z,I2,Z,I2,I2,I2),kron(I2,I2,I2,Z,Z,I2),kron(I2,I2,I2,Z,I2,Z)]
assert all(g*V==V for g in S)
Ap=[W*a*W.T for a in A]
Tp=[]
for a in Ap:
    for g in S: a=(a+g*a*g)/2
    Tp.append(a)
Tj=[W.T*a*W for a in Tp]; T=sum(Tj,s.zeros(64))/3
for t,a in zip(Tj,A):
    assert all(t[i,j]==(a[i,j] if bits[i][2:]==bits[j][2:] else 0) for i in range(64) for j in range(64))
# exact PSD test by rational Schur complement; no tolerance.
checks={}
def psd(A,label):
    assert A==A.T
    a=A.tolist(); n=len(a); pivots=0
    while n:
        assert all(a[i][i]>=0 for i in range(n)),label
        p=next((i for i in range(n) if a[i][i]>0),None)
        if p is None:
            assert all(x==0 for row in a for x in row),label
            break
        v=a[p][p]; rest=[i for i in range(n) if i!=p]
        a=[[a[i][j]-a[i][p]*a[p][j]/v for j in rest] for i in rest]
        n-=1;pivots+=1
    checks[label]={'dimension':A.rows,'positive_pivots':pivots}
for j,a in enumerate(A):
    psd(a,f'input_effect_{j}');psd(s.eye(64)-a,f'input_complement_{j}')
# syndrome recovery uses X1 for 10, X2 for 01, X0 for 11 in a block.
C=s.diag(*[Q(sum(v[2:]),4) for v in bits]); lam=Q(8,3)
D=s.zeros(64); Ks=(T+lam*C)/(1+lam)
for v in synd:
    idx=[index[x,y,*v] for x,y in log]; R=kron(X if v[:2]==(1,1) else I2,X if v[2:]==(1,1) else I2)
    block=R*F*R
    for i,j in it.product(range(4),repeat=2): D[idx[i],idx[j]]=block[i,j]
    touched={i for i in range(2) if any(v[2*i:2*i+2])}
    mu=sum(Q(1,3) for B in [{0,1},{0},{1}] if B&touched)
    assert mu<=lam*Q(sum(v),4)
    psd(T.extract(idx,idx)+lam*Q(sum(v),4)*I4-block,f'syndrome_{v}')
assert T.extract(zero,zero)==F and D.extract(zero,zero)==F
psd(T+lam*C-D,'syndrome_full')
# Flag dephasing and block reset to |0>.  General non-stabilizer flag proof.
def flags(b): return (int(any(b[2:4])),int(any(b[4:6])))
B=s.Matrix(64,64,lambda i,j:Aavg[i,j] if flags(bits[i])==flags(bits[j]) else 0)
L=Q(4,3); Lpen=s.diag(*[Q(2,3)*sum(flags(v)) for v in bits]); Db=s.zeros(64)
for v in synd:
    idx=[index[x,y,*v] for x,y in log]; bad=(bool(any(v[:2])),bool(any(v[2:])))
    for i,u in enumerate(log):
        for j,w in enumerate(log):
            if any(bad[q] and u[q]!=w[q] for q in range(2)): continue
            ru=tuple(0 if bad[q] else u[q] for q in range(2));rw=tuple(0 if bad[q] else w[q] for q in range(2))
            Db[idx[i],idx[j]]=F[log.index(ru),log.index(rw)]
assert B.extract(zero,zero)==F and Db.extract(zero,zero)==F
psd(B+Lpen-Db,'flag_full')
Kb=(B+Lpen)/(1+L)
# Explicit 7-term uniform list (3 effects, 4 flags).
assert Kb==(3*B+2*s.diag(*[sum(flags(v)) for v in bits]))/7
# No-overhead block replacement: correct touched block(s) or reject with I.
blocks=[{0,1},{0},{1}]
Fphysical=[]
Rlocal=[]
for j,J in enumerate(blocks):
    G=s.diag(*[int(not any(flags(b)[q] for q in J)) for b in bits])
    Rj=G*A[j]*G+s.eye(64)-G
    # Construct D_b^*(F_j) on every full syndrome sector, not just on clean input.
    Dj=s.zeros(64)
    for v in synd:
        idx=[index[x,y,*v] for x,y in log]; bad=(bool(any(v[:2])),bool(any(v[2:])))
        for i,u in enumerate(log):
            for l,w in enumerate(log):
                if any(bad[q] and u[q]!=w[q] for q in range(2)): continue
                ru=tuple(0 if bad[q] else u[q] for q in range(2)); rw=tuple(0 if bad[q] else w[q] for q in range(2))
                Dj[idx[i],idx[l]]=Fj[j][log.index(ru),log.index(rw)]
    assert Rj.extract(zero,zero)==Fj[j]
    psd(Rj,f'replace_effect_{j}');psd(s.eye(64)-Rj,f'replace_complement_{j}')
    psd(Rj-Dj,f'replace_full_operator_{j}')
    Rlocal.append(Rj);Fphysical.append(Dj)
Kr=sum(Rlocal,s.zeros(64))/3
assert sum(Fphysical,s.zeros(64))/3==Db
psd(Kr-Db,'replace_full')
psd(F-I4/12,'exact_logical_minimum')
assert (F-I4/12).det()==0
psd(Kr-s.eye(64)/12,'exact_replacement_minimum')
assert Kr.extract(zero,zero)==F
# Worst-case penalty sharpness at singleton bad-block pattern.
for b in range(2):
    test=[{0,1},{0},{1}]; required=sum(Q(1,3) for S0 in test if b in S0)
    assert required==Q(2,3)
# Spectra are only supplementary float verification of exact analytic equality.
def ev(M): return float(np.linalg.eigvalsh(np.array(M,dtype=float))[0])
f=ev(F); e1=ev(Ks); e2=ev(Kb); raw=ev(Aavg)
e3=ev(Kr)
assert abs(e1-f/float(1+lam))<1e-12 and abs(e2-f/float(1+L))<1e-12 and abs(e3-f)<1e-12
out={'python':sys.version,'numpy':np.__version__,'sympy':s.__version__,'platform':platform.platform(),
     'physical_qubits':6,'dimension':64,'syndrome_sectors':16,'exact_psd_checks':checks,'exact_psd_count':len(checks),
     'exact_twirl_entry_checks':3*64*64,'F0':str(F),'lambda_syndrome':str(lam),'lambda_flags':str(L),'flag_uniform_terms':7,'replacement_uniform_terms':3,'exact_logical_and_replacement_minimum':'1/12',
     'spectral_float':{'logical_min':f,'unprotected_raw_min':raw,'syndrome_min':e1,'syndrome_target':f/float(1+lam),'flags_min':e2,'flags_target':f/float(1+L),'replacement_min':e3},'status':'PASS'}
Path(__file__).with_name('repair_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='exact_psd_checks'},indent=2))
