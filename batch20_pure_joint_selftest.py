import sys, numpy as np, importlib.util
spec=importlib.util.spec_from_file_location('m',__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'batch20_pure_joint_compress.py'));m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
from itertools import combinations
P=m.P
def full_rank(Z,N):
    E=list(combinations(range(N),2)); M=len(Z)
    pairs=[(a,b) for a in range(15) for b in range(15) if a>=3 or b>=3]
    ncol=216*len(E)+12*N; rows=[]
    for w in range(M):
        for e,(i,j) in enumerate(E):
            r=np.zeros(ncol,np.int64); fa=m.FS[Z[w,i]]; fb=m.FS[Z[w,j]]
            r[216*e:216*e+216]=[fa[a]*fb[b] for a,b in pairs]; rows.append(r)
        for i in range(N):
            r=np.zeros(ncol,np.int64); r[216*len(E)+12*i:216*len(E)+12*i+12]=m.TSYM[Z[w,i]]
            for e,(a_,b_) in enumerate(E):
                if a_==i: fa=m.FS[Z[w,i]]; gb=m.GS[Z[w,b_]]; r[216*e:216*e+216]=[fa[a]*gb[b] for a,b in pairs]
                if b_==i: ga=m.GS[Z[w,a_]]; fb=m.FS[Z[w,i]]; r[216*e:216*e+216]=[ga[a]*fb[b] for a,b in pairs]
            rows.append(r)
    A=np.array(rows)%P
    return m.rref_rank(A)[0]==ncol
rng=np.random.default_rng(1)
N=4; m.N=N; m.EDGES=list(combinations(range(N),2))
agree=0;tot=0;res=[]
for M in [60,90,120,150,170,190,200,210,220,230,240]:
  for t in range(2):
    Z=rng.integers(0,15,(M,N))
    a=m.certify(Z,t,10**9)[0]; m.KCACHE.clear(); b=full_rank(Z,N)
    res.append((M,a,b)); tot+=1; agree+=(a==b)
print(res); print(agree,tot)
N=3; m.N=N; m.EDGES=list(combinations(range(N),2))
base=np.array([[a,b,(a+b)%15] for a in range(15) for b in range(15)])
res=[]
for k in [0,5,10,20,30,40,60,80,100,110,115,120]:
  for t in range(3):
    keep=rng.permutation(225)[:225-k]; Z=base[np.sort(keep)]
    a,K=m.certify(Z,t,10**9); m.KCACHE.clear(); b=full_rank(Z,N)
    res.append((len(Z),K,a,b))
print(res); print(sum(r[2]==r[3] for r in res),len(res), sum(r[3] for r in res))
