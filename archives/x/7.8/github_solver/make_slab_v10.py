import itertools, math, sys
a=4.3596
n=int(sys.argv[1])
vacuum=14.0
L=a/math.sqrt(2)
fcc=[(0,0,0),(0,.5,.5),(.5,0,.5),(.5,.5,0)]
pts=set()
for species,off in [('Si',0),('C',.25)]:
    for p in fcc:
        for d in itertools.product(range(-2,3),repeat=3):
            x,y,z=[p[i]+off+d[i] for i in range(3)]
            u,v,w=y-x,z,x+y
            if all(-1e-9<=k<1-1e-9 for k in (u,v,w)):
                pts.add((species,round(u,8),round(v,8),round(w,8)))
assert len(pts)==4,pts
rows=[(sp,u*L,v*a,(w+j)*L+vacuum/2) for j in range(n) for sp,u,v,w in sorted(pts)]
assert len(rows)==4*n
out=f"""&CONTROL
  calculation='relax', prefix='sic110', outdir='./tmp', pseudo_dir='./pseudo',
  tprnfor=.true., tstress=.true., nstep=40, forc_conv_thr=5.0d-4, etot_conv_thr=1.0d-5,
/
&SYSTEM
  ibrav=0, nat={len(rows)}, ntyp=2, ecutwfc=40, ecutrho=320, occupations='fixed',
/
&ELECTRONS
  conv_thr=1.0d-9, mixing_beta=0.3,
/
&IONS
  ion_dynamics='bfgs',
/
ATOMIC_SPECIES
Si 28.085 Si.UPF
C 12.011 C.UPF
CELL_PARAMETERS angstrom
{L:.12f} 0 0
0 {a:.12f} 0
0 0 {n*L+vacuum:.12f}
ATOMIC_POSITIONS angstrom
"""
out+='\n'.join(f"{sp} {x:.12f} {y:.12f} {z:.12f}" for sp,x,y,z in rows)
out+='\nK_POINTS automatic\n4 4 1 0 0 0\n'
open('relax.in','w').write(out)
print(out)
