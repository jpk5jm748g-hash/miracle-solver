#!/usr/bin/env python3
"""Independent exact cover arithmetic and direct interband scattering check."""
from fractions import Fraction as F
from pathlib import Path
import math,json,itertools
ROOT=Path(__file__).resolve().parent.parent

def check_partition(leaves):
    root=(F(0),F(3,5),F(0),F(3,5))
    boxes={tuple(map(F,x['box'])) for x in leaves};assert len(boxes)==len(leaves)
    seen=set()
    def walk(b,dep=0):
        assert dep<20
        if b in boxes:seen.add(b);return
        a,c,d,e=b;x=(a+c)/2;y=(d+e)/2
        for s,t in ((a,x),(x,c)):
            for u,v in ((d,y),(y,e)):walk((s,t,u,v),dep+1)
    walk(root);assert seen==boxes
    return len(seen)

def scatter(lx,ly):
    # Four high-symmetry spinors are pure orbital zero; pair coefficients are
    # integers divided by M, exact Slater determinant sign retained.
    M=lx*ly;num=0
    for i,j in itertools.combinations(range(M),2):
        x,y=i%lx,i//lx;u,v=j%lx,j//lx
        adj=((x==u and (y-v)%ly in (1,ly-1)) or (y==v and (x-u)%lx in (1,lx-1)))
        if not adj:continue
        a=(-1)**(x+u+v)-(-1)**(u+x+y) # A=(pi,0), B=(pi,pi)
        b=(-1)**v-(-1)**y # C=0, D=(0,pi)
        num+=a*b
    out=F(num,M*M);assert abs(out)==F(4,M),(lx,ly,out)
    return {'Lx':lx,'Ly':ly,'M':M,'amplitude':str(out)}

def main():
    surface=json.loads((ROOT/'results/R22_surface.json').read_text());assert surface['status']=='PASS'
    n=check_partition(surface['leaves']);assert n==1969 and surface['tested']==2625
    for row in surface['leaves']:
        a,b,c,d=map(F,row['box']);g=F(row['E7_lower'])-F(row['E6_upper'])
        assert g==F(row['center_gap_lower']) and F(row['gap_lower'])==g-6*(b-a+d-c)>F(1,1000)
        assert len(row['blocks'])==9
    globalf=json.loads((ROOT/'results/R22_global_frame.json').read_text())
    assert globalf['status']=='PASS'; nf=check_partition(globalf['leaves']);sym_loss=2*sum(map(F,globalf['reference_symmetry_projector_bounds']))
    for row in globalf['leaves']:
        a,b,c,d=map(F,row['box']);radius=3*(b-a+d-c);g=F(row['E7_lower'])-F(row['E6_upper']);assert 2*radius<g
        r=row['certificate'];assert F(r['leakage'])==3*F(r['residual'])/F(r['separation']) and F(r['gram'])<F(1,1000)
        lo=(F(r['overlap'])/F(101,100)-F(r['leakage'])-F(1,5000))/F(101,100)
        assert lo==F(row['center_injectivity'])
        assert lo-radius/(g-radius)-2*radius-sym_loss==F(row['global_injectivity'])>F(1,100)
    # Gaussian common event with sigma=10^-5, diameter <1/2000.
    K=math.comb(18,3)*math.comb(15,3); expo=F(1,2000)**2/(12*F(1,100000)**2)
    assert expo>20 and sum(F(20)**j/math.factorial(j) for j in range(31))>100*K
    assert F(1,1000)-2*F(1,8000)-F(1,2000)==F(1,4000)
    out={'status':'PASS','surface_partition':n,'frame_partition':nf,'exact_pair_scattering':[scatter(x,y) for x,y in [(6,6),(6,12),(12,12)]], 'gaussian_union_factor':K,'gaussian_exponent':str(expo),'gap_collar_disorder_strict_lower':'1/4000'}
    (ROOT/'results/R22_auxiliary.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
