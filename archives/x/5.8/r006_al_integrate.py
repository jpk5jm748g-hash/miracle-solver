"""Independent mesh-mode quadrature from original QE 7.6 artifacts.
Exact rational q-orbit counting and lambda sums. Frequencies/logs are floating
point evaluations of the printed frequencies, not physical error bounds.
"""
import re, zipfile, json, math, hashlib, itertools
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parent
AL=[('7.5',2,15684002387,'86d52f46911fc95324f466562b2aeae6155f874d4f2c0466ebfd2e3072f61588'),('6.75',2,15683806856,'7caab54b6272b8f6a59d4ad70ca743892da186d355633062299b84b0267b4668'),('7.5',4,15682683832,'de627156bc285318d3e73efba81fa33edc4f7223531bc8499850265749bdb8d8'),('6.75',4,15682024712,'74ada521db931ee5fe9d681805ce12ed1996161f3585c6ab550f8d0bee8c6ea8')]
# QE fcc direct lattice in conventional lattice-parameter units; rows.
A=((F(-1,2),0,F(1,2)),(0,F(1,2),F(1,2)),(F(-1,2),F(1,2),0))
QREG=re.compile(r'^\s*q = \(\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\)',re.M)
LAM=re.compile(r'lambda\(\s*\d+\)\s*=\s*([-\d.]+)')
WIDTH=re.compile(r'Gaussian Broadening:\s*([\d.]+) Ry')
RY_K=13.605693122994/8.617333262145e-5

def parse_case(a,n,aid,digest):
    p=ROOT/f'github-actions-artifact-{aid}.zip'; assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        files=z.namelist(); read=lambda f:z.read(f).decode()
        assert 'JOB DONE.' in read('ph.out')
        grid,nirr,*_=read('al.dyn0').splitlines(); assert list(map(int,grid.split()))==[n]*3
        orbits=[]; seen=set(); modes={}
        for i in range(1,int(nirr)+1):
            dyn=read(f'al.dyn{i}'); qs=QREG.findall(dyn)
            # Each q-star appears in the dynamical-matrix blocks; later diagonalization repeats the representative.
            star=set()
            for q in qs:
                q=tuple(map(F,q)); c=tuple(sum(row[j]*q[j] for j in range(3))%1 for row in A)
                assert all((v*n).denominator==1 for v in c), (n,i,q,c)
                star.add(tuple(int(v*n) for v in c))
            assert star and not(seen&star),(i,star,seen)
            seen|=star; w=F(len(star),n**3); orbits.append({'i':i,'points':len(star),'weight':str(w),'grid_indices':sorted(star)})
            data=read(f'elph.inp_lambda.{i}'); header=data.splitlines()[0].split(); assert tuple(map(F,header[:3]))==tuple(map(F,qs[0]))
            w2=list(map(F,data.splitlines()[1].split())); assert len(w2)==3
            widths=WIDTH.findall(data); vals=list(map(F,LAM.findall(data))); assert len(vals)==3*len(widths)
            assert all(v>=0 for v in vals)
            # For a monatomic cell at Gamma the three acoustic zero modes are removed.
            if (0,0,0) in star: assert star=={(0,0,0)} and all(v==0 for v in vals)
            else: assert all(v>0 for v in w2), (a,n,i,w2)
            for t,width in enumerate(widths):
                modes.setdefault(width,[]).extend({'star':i,'weight':str(w),'w2_Ry2':str(w2[j]),'lambda_printed':str(vals[3*t+j]),'gamma_excluded':(0,0,0) in star} for j in range(3))
        assert seen==set(itertools.product(range(n),repeat=3)); assert sum(F(x['weight']) for x in orbits)==1
        rows=[]
        for width,items in sorted(modes.items()):
            nz=[x for x in items if not x['gamma_excluded']]
            lam=sum(F(x['weight'])*F(x['lambda_printed']) for x in nz)
            lo=sum(F(x['weight'])*max(F(0),F(x['lambda_printed'])-F(1,20000)) for x in nz)
            hi=sum(F(x['weight'])*(F(x['lambda_printed'])+F(1,20000)) for x in nz)
            # The spectral measure is a positive sum of delta masses (lambda_i omega_i / 2).
            wt=[float(F(x['weight'])*F(x['lambda_printed'])) for x in nz]; om=[math.sqrt(float(F(x['w2_Ry2'])))*RY_K for x in nz]
            om_log=math.exp(sum(t*math.log(o) for t,o in zip(wt,om))/float(lam)) if lam else None
            om2=math.sqrt(sum(t*o*o for t,o in zip(wt,om))/float(lam)) if lam else None
            tc={}
            for mu in [.08,.10,.13]:
                d=float(lam)-mu*(1+.62*float(lam))
                tc[str(mu)]=om_log/1.2*math.exp(-1.04*(1+float(lam))/d) if d>0 and om_log else None
            rows.append({'width_Ry':float(width),'lambda':float(lam),'lambda_exact_printed':str(lam),'rounding_interval':[str(lo),str(hi)],'omega_log_K':om_log,'omega2_K':om2,'McMillan_AD_prefactor_estimate_K':tc,'modes':items})
        return {'alat_bohr':float(a),'q_mesh':n,'artifact':aid,'sha256':digest,'q_orbits':orbits,'rows':rows,'gamma_convention':'exclude the three Gamma translations, matching QE printed zeros; continuum low-q cell not bounded','q2r_status':'failed missing fifth smearing file; independent discrete quadrature uses completed PH outputs'}
if __name__=='__main__':
    data=[parse_case(*x) for x in AL]
    (ROOT/'r006_al_integrals.json').write_text(json.dumps(data,indent=2)+'\n')
    for a in data:
        print(a['alat_bohr'],a['q_mesh'],'weights',[r['points'] for r in a['q_orbits']]); print([(r['width_Ry'],round(r['lambda'],6),round(r['omega_log_K'],3),r['McMillan_AD_prefactor_estimate_K']['0.1']) for r in a['rows']])
