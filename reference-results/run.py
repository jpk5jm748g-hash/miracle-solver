import subprocess,math,re,json,itertools
from pathlib import Path
rows=[]
cases=[(r,w,g,l) for r,w,g,l in itertools.product((48,64),(.47,.48,.49),(.19,.20,.21),(1.545,1.55,1.555))]
cases += [(96,.48,.20,l) for l in (1.545,1.55,1.555)]
for r,w,g,l in cases:
    key=f'r{r}_w{w}_g{g}_l{l}'
    center=(w+g)/2
    ctl=f"""(set! geometry-lattice (make lattice (size no-size 4 3)))
(set! resolution {r})
(set! num-bands 2)
(set! tolerance 1e-9)
(set! default-material (make dielectric (epsilon {1.444**2})))
(define silicon (make dielectric (epsilon {3.476**2})))
(set! geometry (list (make block (center 0 {-center} 0) (size infinity {w} 0.22) (material silicon)) (make block (center 0 {center} 0) (size infinity {w} 0.22) (material silicon))))
(define ks (find-k EVEN-Z (/ 1 {l}) 1 2 (vector3 1 0 0) 1e-8 1.5 0.94 2.25))
(display "RESULT_K ") (write ks) (newline)
"""
    Path(key+'.ctl').write_text(ctl)
    z=subprocess.run(['mpb',key+'.ctl'],capture_output=True,text=True,timeout=95)
    Path(key+'.log').write_text(z.stdout+z.stderr)
    z.check_returncode()
    m=re.search(r'RESULT_K\s+\(([^)]+)\)',z.stdout)
    assert m, key
    k=sorted(map(float,m.group(1).split()))
    assert len(k)==2 and 1.444<k[0]*l<k[1]*l<3.476
    rows.append(dict(resolution=r,width_um=w,gap_um=g,wavelength_um=l,k=k,kappa=math.pi*(k[1]-k[0]),neff=l*sum(k)/2))
Path('modes.json').write_text(json.dumps(rows,indent=2)+'\n')
for r in (48,64,96):
    a,b,c=sorted((z for z in rows if z['resolution']==r and z['width_um']==.48 and z['gap_um']==.20),key=lambda z:z['wavelength_um'])
    ng=(sum(a['k'])-sum(c['k']))/2/(1/a['wavelength_um']-1/c['wavelength_um'])
    print('REFERENCE',r,'secant_group_index',ng,'central_kappa',b['kappa'])
print('PASS',len(rows),'vector mode pairs; discrete nondispersive reference only')
