#!/usr/bin/env python3
"""Raw external artifact checks, finite-q diagnostic and exact model loss budgets.
No inference of uncomputed data. All finite-difference results are diagnostics,
not certified anharmonic force constants or linewidths.
"""
from pathlib import Path
import json, hashlib, zipfile, re, math
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parent; G=ROOT/'github_solver'
def open_verified(name,sha):
    p=G/name;assert hashlib.sha256(p.read_bytes()).hexdigest()==sha;return zipfile.ZipFile(p)
def qe():
    rows=[]
    for cut,k,sha in [(40,4,'fb151244aed1e2e27d2abaf486d7acf70d916d5754ecc1741dc48e3adce2eb61'),(60,6,'e27a9c745c098efe2794725a3f5c079cd11c2306e509596d3e880ac58e72197a')]:
        name=f'qe_run_48934524823_{cut}_k{k}.zip';d=f'cut-{cut}-k-{k}/'
        with open_verified(name,sha) as z:
            for p in ['scf.out','ph.out','q2r.out','matdyn.out']:assert 'JOB DONE.' in z.read(d+p).decode(),p
            assert len(z.read(d+'sic.fc'))>0 and all(d+'sic.dyn'+str(i) in z.namelist() for i in range(4))
            lines=z.read(d+'sic.freq').decode().splitlines()[1:]; assert len(lines)==10
            modes=[]
            for a,b in zip(lines[::2],lines[1::2]):
                q=list(map(float,a.split()[:3]));m=list(map(float,b.split()));assert len(m)==6;modes.append(dict(q_cartesian_in_2pi_over_a=q,frequency_cm_inv=m))
            rows.append(dict(cut_Ry=cut,k_mesh=k,q_mesh=[2,2,2],sha256=sha,modes=modes,force_constants_bytes=len(z.read(d+'sic.fc'))))
    return rows

def frame():
    with open_verified('fem_run_48934784148.zip','4cbc2c9c22523a16f8b6a69889cff3dc9f1025aa6af0c1934e9b1c4bf0339536') as z:
        rows=json.loads(z.read('results.json'));assert len(rows)==3
        for r in rows:assert 1<=r['G']<=4/3 and r['relative_free_residual']<1e-8
        return dict(rows=rows,conductance_analytical=[1,4/3],nonflatness_last_relative_change=(rows[-1]['pressure_nonflatness']-rows[-2]['pressure_nonflatness'])/rows[-2]['pressure_nonflatness'],scope='generic dimensionless plate-and-post solid, linear thermoelastic; no optical or actual device simulation')

def budgets():
    d=json.loads((ROOT/'efficiency_v9.json').read_text());w=max(d['rows'],key=lambda r:r['efficiency_lower'])['witness'];P=F(math.floor(w['power_W_m2'][0]));Q=F(math.ceil(w['heat_W_m2'][1]));b=[]
    for eta in [F('.10'),F('.12'),F('.14')]:
        extra= P/eta-Q;aux=P-eta*Q
        assert extra>0
        b.append(dict(target_efficiency=float(eta),extra_heat_max_W_m2_no_extra_electric=float(extra),extra_electric_max_W_m2_no_extra_heat=float(aux)))
    return dict(witness_voltage=w['voltage_V'],P_lower_W_m2=int(P),Q_upper_W_m2=int(Q),bounds=b,exergy_efficiency=[d['global_efficiency'][0]/.7,d['global_efficiency'][1]/.7])

def frozen_available():
    """Metadata JSON lists only actual downloaded artifacts; do not parse an incomplete attempt."""
    p=G/'v9_frozen_artifacts.json';rows=[]
    if not p.exists():return rows
    # QE force output uses Ry/bohr; summed Cartesian force is generalized force conjugate to component shift in angstrom.
    Ry=13.605693122994;bohr=.529177210903
    for m in json.loads(p.read_text()):
        with open_verified(m['file'],m['sha256']) as z:
            vals={}
            for name in z.namelist():
                if not name.endswith('/scf.out'):continue
                s=z.read(name).decode(errors='replace')
                if 'JOB DONE.' not in s:continue
                # Last total energy and C force in a completed output.
                e=re.findall(r'!\s+total energy\s+=\s+([-+\d.Ee]+)\s+Ry',s);f=re.findall(r'atom\s+2\s+type\s+2\s+force\s+=\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)',s)
                if not (e and f):continue
                shift=float(z.read(name.replace('scf.out','displacement.txt')).decode());vals[shift]=[float(e[-1])*Ry,sum(map(float,f[-1]))*Ry/bohr]
            deriv=[]
            if all(a in vals for a in [0.,-.02,-.01,-.005,.005,.01,.02]):
                for h in [.005,.01,.02]:
                    fm=vals[-h][1];f0=vals[0.][1];fp=vals[h][1]
                    deriv.append(dict(step_A=h,second_energy_derivative_eV_A2=-(fp-fm)/(2*h),third_energy_derivative_eV_A3=-(fp+fm-2*f0)/h**2))
                for h in [.005,.01]:
                    # F(2h)-2F(h)+2F(-h)-F(-2h) = 2h^3 F'''(0)+O(h^5).
                    v=-(vals[2*h][1]-2*vals[h][1]+2*vals[-h][1]-vals[-2*h][1])/(2*h**3)
                    next(r for r in deriv if r['step_A']==h)['fourth_energy_derivative_eV_A4']=v
            rows.append(dict(**m,complete=len(vals)==7,completed_displacements=vals,finite_difference=deriv,scope='fixed-lattice path; derivative convergence diagnostic, no linewidth'))
    return rows

if __name__=='__main__':
    out=dict(bulk_coarse=qe(),frame=frame(),loss_budget=budgets(),frozen=frozen_available());(ROOT/'v9_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
