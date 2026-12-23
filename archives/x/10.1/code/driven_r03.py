"""Full second-order Kelvin--Voigt forced response at the optical beat.
This reuses curved Galerkin assembly without interpreting individual modes as converged.
Run OPENBLAS_NUM_THREADS=1 python code/driven_r03.py after advance_r03.py.
"""
# Load definitions only, avoid rerunning the eigenspectrum experiment.
import pathlib, json, math, sys
P=pathlib.Path(__file__).resolve().parents[1]
# The main script's definitions and optical calculations precede the explicit elastic sweep.
source=(P/'code'/'advance_r03.py').read_text()
exec(compile(source.split('rows=[]\nfor p in (6,8,10,12,14,16,18):')[0],str(P/'code'/'advance_r03.py'),'exec'))
from scipy.linalg import solve
from scipy.optimize import minimize_scalar
w=2*math.pi*beat
rat=w*rho/1e21
rows=[]
for p in (10,14,18,20,22,24):
    a=assembly(p,p+9)
    K,Kv,M=a['K'],a['Kv'],a['M']; f=a['drive'].conj(); H0=K-w*rat*M; Di=w/1e9*Kv
    match=float((f.conj()@solve(Di,f,assume_a='pos')).real/4)
    # A fixed-force complex response, not a laser-pump self-consistent converter.
    def evaluate(load_Hz):
        De=rat*(2*math.pi*load_Hz)*M
        Z=H0-1j*(Di+De); x=solve(Z,f,assume_a='gen',check_finite=False)
        internal=float((x.conj()@Di@x).real); ext=float((x.conj()@De@x).real); total=float((f.conj()@x).imag)
        return dict(load_Hz=load_Hz,extraction=ext,internal=internal,total_work=total,extraction_fraction=ext/total,work_ledger_relative=abs(total-internal-ext)/max(abs(total),1e-300),linear_residual=float(np.linalg.norm(Z@x-f)/np.linalg.norm(f)),matched_bound=match,fraction_of_matched_bound=ext/match)
    # coarse logarithmic sweep followed by bracketed local search; no global numerical optimum claim.
    grid=np.logspace(5,9,17); vals=[evaluate(float(t)) for t in grid]; j=int(np.argmax([v['extraction'] for v in vals])); lower=grid[max(0,j-1)]; upper=grid[min(len(grid)-1,j+1)]
    opt=minimize_scalar(lambda x:-evaluate(10**x)['extraction'],bounds=(math.log10(lower),math.log10(upper)),method='bounded',options={'xatol':.005})
    best=evaluate(10**opt.x); fixed=evaluate(1e8); worst=max(v['work_ledger_relative'] for v in vals+[best,fixed]); maxratio=max(v['fraction_of_matched_bound'] for v in vals+[best,fixed]); assert worst<1e-8 and maxratio<1+1e-8
    row=dict(p=p,dimension=len(f),best_sampled=best,fixed_100MHz=fixed,matched_bound=match,max_ledger_error=worst,max_bound_fraction=maxratio)
    rows.append(row); print(row,flush=True)
    del a,K,Kv,M,H0,Di,f
(P/'data'/'r03_driven.json').write_text(json.dumps(dict(scope='Fixed PE force at the optical beat, mass-proportional distributed extraction. No real acoustic coupler, no optical backaction. Exact finite-system complex impedance, floating arithmetic.',beat_Hz=beat,convergence=rows),indent=2))
