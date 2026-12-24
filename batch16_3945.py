# Exact certification for Theorem 97 (book p.10174, Eq. 10.4.222-10.4.223), with Theorem 95 decoder (p.10173).
# Certified claims (all exact rational arithmetic, < 1 s):
#  (A) The parity-check matrix H of Eq. (10.4.220) equals the one derived from S1..S4 = XZZXI, IXZZX, XIXZZ, ZXIXZ
#      (x-bit for X, z-bit for Z, both for Y), and the 15 single-pair errors have 15 distinct nonzero syndromes.
#  (B) Enumerating all 4^5 = 1024 pair-symbol patterns with weight (p/3)^w (1-p)^(5-w) and the single-pair
#      minimum-weight syndrome decoder, the probability of a wrong logical label pair is, as a polynomial
#      identity in p, f(p) = 10p^2(1-p)^3 + 70/9 p^3(1-p)^2 + 10/3 p^4(1-p) + 22/27 p^5.
#  (C) For every weight w, the three nonzero logical-label errors occur with equal counts (hence equally likely
#      conditional on a nonzero decoded label error), so the recursion p_{h+1} = f(p_h) is closed.
#  (D) p* = (3 - sqrt 6)/4 satisfies f(p*) = p*; f(p)/p - 1 = (16p^2 - 24p + 3) q(p) with rational q,
#      q < 0 on [0, 1/7] (Sturm count 0 roots + sign), and p* < 1/7, hence f(p) < p on (0, p*).
#  (E) f(p) > p on (p*, 1/5] and f(p) > 1/7 > p* on [1/5, 1] (Sturm); hence p0 > p* implies p_h > p* for all h.
#  Consequence: p_h -> 0 iff p0 < p* (p0 in [0,1]); p0 = p* is stationary.
from fractions import Fraction as F
from itertools import product
G=['XZZXI','IXZZX','XIXZZ','ZXIXZ']
H=[[1 if c in 'XY' else 0 for c in g]+[1 if c in 'ZY' else 0 for c in g] for g in G]
# transcription of Eq. (10.4.220) read column by column from the printed matrix
cols=[(1,0,1,0),(0,1,0,1),(0,0,1,0),(1,0,0,1),(0,1,0,0),(0,0,0,1),(1,0,0,0),(1,1,0,0),(0,1,1,0),(0,0,1,1)]
assert [[c[r] for c in cols] for r in range(4)]==H
def synd(e):  # e: list of 5 symbols (a,b)
    xi=[a for a,b in e]+[b for a,b in e]
    return tuple(sum(H[r][k]*xi[k] for k in range(10))%2 for r in range(4))
syms=[(0,0),(1,0),(0,1),(1,1)]
dec={}
for i in range(5):
    for s in syms[1:]:
        e=[(0,0)]*5; e[i]=s; sy=synd(e); assert sy!=(0,0,0,0) and sy not in dec; dec[sy]=e
assert len(dec)==15
dec[(0,0,0,0)]=[(0,0)]*5
cnt={}  # cnt[w][label]
for e in product(syms,repeat=5):
    w=sum(s!=(0,0) for s in e)
    c=dec[synd(list(e))]
    r=[(a^c2[0],b^c2[1]) for (a,b),c2 in zip(e,c)]
    lab=(sum(a for a,b in r)%2,sum(b for a,b in r)%2)
    cnt.setdefault(w,{}).setdefault(lab,0); cnt[w][lab]+=1
# (C) symmetry
for w in cnt:
    nz=[cnt[w].get(l,0) for l in [(1,0),(0,1),(1,1)]]
    assert nz[0]==nz[1]==nz[2],(w,nz)
# polynomial arithmetic, coefficient lists low->high
def pmul(a,b):
    r=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def padd(a,b):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
def ppow(a,n):
    r=[F(1)]
    for _ in range(n): r=pmul(r,a)
    return r
def trim(a):
    a=list(a)
    while len(a)>1 and a[-1]==0: a.pop()
    return a
P=[F(0),F(1)]; Q=[F(1),F(-1)]
fenum=[F(0)]
for w in cnt:
    bad=sum(v for l,v in cnt[w].items() if l!=(0,0))
    fenum=padd(fenum,[F(bad)*c for c in pmul(ppow([F(0),F(1,3)],w),ppow(Q,5-w))])
fbook=[F(0)]
for coef,k in [(F(10),2),(F(70,9),3),(F(10,3),4),(F(22,27),5)]:
    fbook=padd(fbook,[coef*c for c in pmul(ppow(P,k),ppow(Q,5-k))])
assert trim(fenum)==trim(fbook), (trim(fenum),trim(fbook))
f=trim(fbook)
# (D) h(p) = f(p)/p - 1
assert f[0]==0
h=trim(padd(f[1:],[F(-1)]))
def pdivmod(a,b):
    a=trim(a); b=trim(b); qd=[F(0)]*max(1,len(a)-len(b)+1); a=a[:]
    while len(a)>=len(b) and any(a):
        k=len(a)-len(b); c=a[-1]/b[-1]; qd[k]=c
        for i,y in enumerate(b): a[i+k]-=c*y
        a=trim(a[:-1]) if len(a)>1 else a
        if len(a)<len(b): break
    return trim(qd),trim(a)
qq,rem=pdivmod(h,[F(3),F(-24),F(16)])
assert all(x==0 for x in rem),rem
def ev(a,x): return sum(c*x**i for i,c in enumerate(a))
def deriv(a): return trim([i*a[i] for i in range(1,len(a))]) if len(a)>1 else [F(0)]
def sturm_count(a,lo,hi):
    seq=[trim(a),deriv(a)]
    while len(seq[-1])>1 or seq[-1][0]!=0:
        _,r=pdivmod(seq[-2],seq[-1]); r=[-x for x in r]
        if all(x==0 for x in r): break
        seq.append(trim(r))
    def V(x):
        vals=[ev(s,x) for s in seq]; vals=[v for v in vals if v!=0]
        return sum(1 for i in range(len(vals)-1) if (vals[i]>0)!=(vals[i+1]>0))
    return V(lo)-V(hi)  # distinct roots in (lo,hi]
assert ev(qq,F(0))!=0 and ev(qq,F(1,7))!=0
assert sturm_count(qq,F(0),F(1,7))==0 and ev(qq,F(0))<0
# p* < 1/7 : (3-sqrt6)/4 < 1/7 <=> 21-28 < ... check: 3-4/7 < sqrt6 <=> (17/7)^2=289/49 < 6=294/49
assert F(17,7)**2<6
# p*>0 and 16p^2-24p+3>0 on [0,p*) is immediate (p* smallest root, leading coeff>0)
# f(p*)=p* follows from h(p*)=0 via the exact factorisation.
# (E) q < 0 on [0,1/5] (so f(p) > p on (p*,1/5], since 16p^2-24p+3 < 0 there), and f(p) - 1/7 > 0 on [1/5,1].
assert sturm_count(qq,F(0),F(1,5))==0 and ev(qq,F(1,5))<0
g=trim(padd(f,[F(-1,7)]))
assert ev(g,F(1,5))>0 and sturm_count(g,F(1,5),F(1))==0
# p* > 1/8 > 0 not needed; p* < 1/5 since p* < 1/7.  Hence p > p*  =>  f(p) > p*  (case split at 1/5).
print("f =",[str(c) for c in f]); print("q =",[str(c) for c in qq]); print("all certified")
