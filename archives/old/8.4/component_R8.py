"""MPB component workflow reproduction (requires MPB 1.11.1 installed)."""
import subprocess,math,re,json
out=[]
for res in (32,48,64):
 for gap in (.2,.3,.4):
  center=(.48+gap)/2
  ctl=f'''(set! geometry-lattice (make lattice (size no-size 4 3)))
(set! resolution {res})
(set! num-bands 2)
(set! tolerance 1e-9)
(set! default-material (make dielectric (epsilon {1.444**2})))
(define silicon (make dielectric (epsilon {3.476**2})))
(set! geometry (list (make block (center 0 {-center} 0) (size infinity 0.48 0.22) (material silicon)) (make block (center 0 {center} 0) (size infinity 0.48 0.22) (material silicon))))
(define ks (find-k EVEN-Z (/ 1 1.55) 1 2 (vector3 1 0 0) 1e-8 1.5 0.94 2.24))
(display "RESULT_K ") (write ks) (newline)
'''
  open('pair.ctl','w').write(ctl)
  r=subprocess.run(['mpb','pair.ctl'],capture_output=True,text=True,timeout=95,check=True)
  k=list(map(float,re.search(r'RESULT_K\s+\(([^)]+)\)',r.stdout).group(1).split()))
  assert len(k)==2 and 1.444<min(k)*1.55<=max(k)*1.55<3.476
  row=dict(resolution=res,gap_um=gap,k_cycles_per_um=k,neff_mean=1.55*sum(k)/2,kappa_rad_per_um=math.pi*abs(k[0]-k[1]));out.append(row);print('PAIR_RESULT',json.dumps(row),flush=True)
open('modes_reproduced.json','w').write(json.dumps(out,indent=2))
