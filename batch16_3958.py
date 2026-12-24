# Certifies (exact, finite): for the [[5,1,3]] code with generators
# g1=XZZXI, g2=IXZZX, g3=XIXZZ, g4=ZXIXZ (book p.10214, Eq. 10.4.288):
#  (a) generators commute pairwise and are independent (stabilizer group order 16);
#  (b) all 15 nonidentity stabilizers have weight 4;
#  (c) the 15 single-qubit Pauli errors have 15 distinct nonzero syndromes, equal to the printed table;
#  (d) L=IIXYX commutes with all generators, anticommutes with ZZZZZ (so not in the stabilizer), weight 3.
# Also certifies the threshold of Theorem 97 (p.10174): f(p)=70/9 p^3(1-p)^2+10/3 p^4(1-p)+22/27 p^5
#  (plus leading term 10p^2(1-p)^3, Eq. 10.4.222) has f(p*)=p* at p*=(3-sqrt6)/4, checked exactly in Q(sqrt6).
from itertools import product
from fractions import Fraction as F
def vec(s):
    x=[1 if c in 'XY' else 0 for c in s]; z=[1 if c in 'ZY' else 0 for c in s]; return x,z
def sp(a,b):
    (x1,z1),(x2,z2)=vec(a),vec(b); return sum(x1[i]*z2[i]+z1[i]*x2[i] for i in range(5))%2
def mul(a,b):
    (x1,z1),(x2,z2)=vec(a),vec(b); x=[(x1[i]+x2[i])%2 for i in range(5)]; z=[(z1[i]+z2[i])%2 for i in range(5)]
    return ''.join('I' if (xx,zz)==(0,0) else 'X' if (xx,zz)==(1,0) else 'Z' if (xx,zz)==(0,1) else 'Y' for xx,zz in zip(x,z))
G=['XZZXI','IXZZX','XIXZZ','ZXIXZ']
assert all(sp(a,b)==0 for a in G for b in G)
S=set()
for bits in product([0,1],repeat=4):
    p='IIIII'
    for b,g in zip(bits,G):
        if b: p=mul(p,g)
    S.add(p)
assert len(S)==16
assert all(sum(c!='I' for c in s)==4 for s in S if s!='IIIII')
table={}
for site in range(5):
    for P in 'XYZ':
        e='I'*site+P+'I'*(4-site)
        table[(site+1,P)]=''.join(str(sp(e,g)) for g in G)
printed={'X':['0001','1000','1100','0110','0011'],'Y':['1011','1101','1110','1111','0111'],'Z':['1010','0101','0010','1001','0100']}
for P in 'XYZ':
    for s in range(5): assert table[(s+1,P)]==printed[P][s],(s,P,table[(s+1,P)])
vals=list(table.values()); assert len(set(vals))==15 and '0000' not in vals
L='IIXYX'; assert all(sp(L,g)==0 for g in G) and sp(L,'ZZZZZ')==1 and L not in S
# threshold: work in Q(sqrt6): numbers a+b*sqrt6
class Q6:
    def __init__(s,a,b=0): s.a=F(a); s.b=F(b)
    def __add__(s,o): o=o if isinstance(o,Q6) else Q6(o); return Q6(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __sub__(s,o): o=o if isinstance(o,Q6) else Q6(o); return Q6(s.a-o.a,s.b-o.b)
    def __rsub__(s,o): return Q6(o)-s
    def __mul__(s,o): o=o if isinstance(o,Q6) else Q6(o); return Q6(s.a*o.a+6*s.b*o.b,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def __pow__(s,n):
        r=Q6(1)
        for _ in range(n): r=r*s
        return r
p=Q6(F(3,4),F(-1,4)); q=1-p
f=10*p**2*q**3+F(70,9)*p**3*q**2+F(10,3)*p**4*q+F(22,27)*p**5
d=f-p; assert d.a==0 and d.b==0, (d.a,d.b)
print("all certified")
