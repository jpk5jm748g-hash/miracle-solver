"""Read exact printed frozen-displacement records and compute independent energy/force fits.
Numerical differences, not certified derivatives of an infinite-resolution DFT energy.
"""
from pathlib import Path
from fractions import Fraction as F
from math import sqrt,pi
import zipfile,json,hashlib
ROOT=Path(__file__).resolve().parent
ART=[(16589644710,'a2d764f8d30e5e56e9292078e02faccf1a4ce22ad95ffe6ff14bfe2e74119194'),(16590693109,'d29c5d6e16de41dc47f94be0f121554f387d06dccfedf8402b31695329e58a33')]
EV=F('13.605693122994'); A0=F('0.529177210544'); H=[F('0.02'),F('0.04'),F('0.08')]
# interpolation at t=0 from t=h^2; coefficient vectors for degree <= 2

def solve3(A,b):
    a=[list(r)+[v] for r,v in zip(A,b)]
    for i in range(3):
        p=next(j for j in range(i,3) if a[j][i]);a[i],a[p]=a[p],a[i]
        z=a[i][i];a[i]=[v/z for v in a[i]]
        for j in range(3):
            if j==i:continue
            z=a[j][i];a[j]=[v-z*w for v,w in zip(a[j],a[i])]
    return [r[-1] for r in a]

def calc(rows,cut):
    rr={F(x['dx_A']):x for x in rows if int(x['cut_Ry'])==cut};assert set(rr)=={F(0),*H,*[-h for h in H]}
    e0=rr[0]['energy_Ry']; es=[(rr[h]['energy_Ry']+rr[-h]['energy_Ry'])/2-e0 for h in H]
    fs=[(rr[-h]['force2_Ry_bohr'][0]-rr[h]['force2_Ry_bohr'][0])/2 for h in H]
    t=[h*h for h in H]; X=[[F(1),v,v*v] for v in t]
    eco=solve3(X,[v/h**2 for v,h in zip(es,H)]); fco=solve3(X,[v/h for v,h in zip(fs,H)])
    # F is in Ry/Bohr, derivative dE/dd_A = -F/a0. Express both in eV/A^n.
    efit=[eco[i]*EV for i in range(3)]
    ffit=[fco[i]*EV/A0/(2*(i+1)) for i in range(3)]
    ecurv=2*efit[0];fcurv=2*ffit[0]
    # printed rounding only: each E +/- 0.5e-8 Ry; each force +/-0.5e-8 Ry/Bohr.
    W=[solve3(X,[F(int(j==i)) for j in range(3)])[0] for i in range(3)]
    er=2*EV*sum(abs(w)/h**2 for w,h in zip(W,H))*F('0.00000001')
    fr=EV/A0*sum(abs(w)/h for w,h in zip(W,H))*F('0.000000005')
    def cm(k):return sqrt(float(k)*1.602176634e-19/1e-20/(12.011*1.66053906660e-27/2))/(2*pi*29979245800)
    return dict(cut_Ry=cut,k=int(rr[0]['k']),energy_curvature_eV_A2=float(ecurv),force_curvature_eV_A2=float(fcurv),energy_fit_coefficients_eV_per_A_even=[float(x) for x in efit],force_fit_coefficients_eV_per_A_even=[float(x) for x in ffit],energy_curvature_printed_rounding_eV_A2=float(er),force_curvature_printed_rounding_eV_A2=float(fr),energy_fit_wavenumber_cm1=cm(ecurv),force_fit_wavenumber_cm1=cm(fcurv),effective_energy_curvature=[float(2*v*EV/h**2) for v,h in zip(es,H)],effective_force_curvature=[float(v*EV/A0/h) for v,h in zip(fs,H)],max_even_energy_asymmetry_Ry=float(max(abs(rr[h]['energy_Ry']-rr[-h]['energy_Ry']) for h in H)),max_force_odd_defect_Ry_bohr=float(max(abs(rr[h]['force2_Ry_bohr'][0]+rr[-h]['force2_Ry_bohr'][0]) for h in H)))
if __name__=='__main__':
    out=[]
    for aid,digest in ART:
        p=ROOT/f'github-actions-artifact-{aid}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
        with zipfile.ZipFile(p) as z:
            assert z.testzip() is None
            rows=json.loads(z.read('results.json'),parse_float=F);assert len(rows)==14
            for n in z.namelist():
                if n.endswith('.out'):assert 'JOB DONE' in z.read(n).decode() and 'convergence has been achieved' in z.read(n).decode()
        rec=dict(artifact=aid,sha256=digest,a_A=float(rows[0]['a_A']),fits=[calc(rows,cut) for cut in [50,70]])
        out.append(rec);print(json.dumps(rec,indent=2))
    (ROOT/'r007_frozen_mode.json').write_text(json.dumps(out,indent=2)+'\n')
