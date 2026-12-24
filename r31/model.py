"""3.11 (ii) bare model, re-entered from the book (p.2838 Table S3, p.2734 Table III,
p.2916 'h_gamma = V + A/gamma').  Independent re-implementation; values checked
against archive MOBIUS_SCAR_V31 src/v9_geometry_gaussian_fullspin.py and v7_native_mobius_exact.py."""
from fractions import Fraction as Q
L=7; N=14
P=((120,26,-17),(22,22,-41),(81,95,45),(38,120,-42),(-16,95,71),(-59,117,-17),(-91,29,70),
   (-105,29,-29),(-96,-70,52),(-72,-65,-45),(-9,-119,53),(18,-111,-44),(23,-24,49),(98,-71,2))
ROOTS=((281,1),(294,-1),(390,2),(401,-1),(402,-1),(1121,1),(1158,-1))
PAIR=tuple((i,j) for i in range(N) for j in range(i+1,N))
def dsq(e):
    a,b=P[e[0]],P[e[1]]; return sum((x-y)**2 for x,y in zip(a,b))
W={e:Q(100**6,dsq(e)**3) for e in PAIR}          # (ell/r)^6, exact
def screw(m):
    out=0
    for j in range(L):
        for a in (0,1):
            if (m>>(2*j+a))&1:
                j2=(j+1)%L; a2=1-a if j==L-1 else a; out|=1<<(2*j2+a2)
    return out
def vector():
    c={}
    for r,w in ROOTS:
        m=r
        for t in range(2*L):
            c[m]=c.get(m,0)+w*(-1)**t; m=screw(m)
        assert m==r
    return {m:v for m,v in c.items() if v}
VEC=vector()
assert len(VEC)==98 and sum(v*v for v in VEC.values())==140 and all(bin(m).count('1')==4 for m in VEC)
def energy(m): return sum((w for (i,j),w in W.items() if m>>i&1 and m>>j&1),Q(0))
B=Q(5420503)/Q(41,10)**6      # rad/us, u = B t
RMAX=Q(5,4)/147+Q(1,5000)     # per us, V31/V32 rate box at tau_m=147, lambda<=1.25
