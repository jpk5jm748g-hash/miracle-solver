#!/usr/bin/env python3
"""Exact rational transport and reduced coupled-gap certificate; original QE log parsing.
No external solver is called here. Scope is given in v11_extension.tex.
"""
from fractions import Fraction as F
from pathlib import Path
import json, zipfile, re, hashlib, math
R=Path(__file__).resolve().parent
# exact bounds for ln 2 via atanh(1/3)
N=50
l=sum((F(2,(2*k+1)*3**(2*k+1)) for k in range(N)),F(0))
u=l+F(2,(2*N+1)*3**(2*N+1))*F(9,8)
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[1],a[1]-b[0])
def mul(a,b):
    t=[i*j for i in a for j in b];return min(t),max(t)
def term(j,m,A=1,B=2):
    p=F(1,2**(j*m*A));q=F(1,2**(j*m*B));a=A*p-B*q;b=p-q
    fun=lambda x:a/(j*m*x)+b/(j*m*x)**2
    return fun(u),fun(l)
def integ(j,fermion,M=32,A=1,B=2):
    z=(F(0),F(0))
    for m in range(1,M+1):
        a=term(j,m,A,B)
        z=(sub if fermion and m%2==0 else add)(z,a)
    q=F(1,2**(j*A));tail=F(B*B-A*A,2)*q**(M+1)/(1-q)
    return (z[0]-(tail if fermion else 0),z[1]+tail)
kB=F('1.380649e-23');h=F('6.62607015e-34');E0=(kB*1200*l,kB*1200*u)
scale=tuple(i/h for i in mul(E0,E0));eV=F('1.602176634e-19')
fmt=lambda z:[float(z[0]),float(z[1])]
exact=lambda z:list(map(str,z))
transport={}
for key,fermion,A,B in [('phonon_surrogate',False,1,2),('fermion',True,1,2),('photon_surrogate',False,2,3)]:
    j=sub(integ(3,fermion,A=A,B=B),integ(4,fermion,A=A,B=B));w=mul(scale,j)
    assert j[0]>0
    transport[key]={'normalized_integral':fmt(j),'normalized_exact':exact(j),'current_W':fmt(w),'current_exact_W':exact(w),'interval_width_W':float(w[1]-w[0]),'band_eV':fmt((A*E0[0]/eV,B*E0[1]/eV))}
total=(F(0),F(0))
for entry in transport.values():total=add(total,tuple(map(F,entry['current_exact_W'])))
transport['total_W']=fmt(total);transport['total_exact_W']=exact(total);transport['total_width_W']=float(total[1]-total[0])
transport['entropy_W_K']=[v*(1/300-1/400) for v in transport['total_W']]
transport['band_eV']=fmt((E0[0]/eV,2*E0[1]/eV));transport['ln2_exact']=exact((l,u))
# Surface evidence, same recorded pseudo digests; archived original ZIPs unmodified.
expected={'pseudo/C.UPF':'f3538158e59976e2d05079f4b7bdf890ee0c40d3bc3f4c49198762049cc80037','pseudo/Si.UPF':'669fb75395a9d26973b0ea1ce8223bbcb30d3396c5d48bf5e794d1243c52375a'}
expected_archive={3:'b25ed06c0c451098d7b389ff554cf1b748d8db4dd34904d55a929bdefa5140d8',4:'bc00650a08f2e2f743c0399b16a654a3f42be005554a5f0f416d8d6daff38664'}
rows=[]
for n in (3,4):
    p=R/'github_solver'/f'qe_run_49106725867_public-sic110-slab-{n}.zip'
    digest=hashlib.sha256(p.read_bytes()).hexdigest();assert digest==expected_archive[n]
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        assert {k:hashlib.sha256(z.read(k)).hexdigest() for k in expected}==expected
        s=z.read('relax.out').decode();ini=z.read('relax.in').decode();assert all(x in s for x in ('JOB DONE.','End of BFGS Geometry Optimization','bfgs converged'))
        def atoms(q):return [(v[0],*map(F,v[1:])) for v in re.findall(r'^\s*(Si|C)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s*$',q,re.M)]
        a=atoms(ini.split('ATOMIC_POSITIONS angstrom')[1].split('K_POINTS')[0]);b=atoms(s.split('Begin final coordinates')[-1].split('End final coordinates')[0]);assert len(a)==len(b)==4*n
        sides=[[i for i,r in enumerate(a) if abs(r[3]-q)<F('1e-6')] for q in (min(r[3] for r in a),max(r[3] for r in a))];assert all(len(i)==2 for i in sides)
        signed=[]
        for sign,ids in zip((-1,1),sides):
            zz={b[i][0]:b[i][3] for i in ids};signed.append(sign*(zz['C']-zz['Si']))
        energy=F(re.findall(r'Final energy\s*=\s*([-\d.]+)',s)[-1])
        row=dict(n_atoms=len(b),sha256=digest,energy_Ry=float(energy),energy_Ry_exact=str(energy),gradient_error=float(re.findall(r'Gradient error\s*=\s*([\d.Ee+\-]+)',s)[-1]),bfgs_steps=int(re.findall(r'bfgs converged in\s+\d+ scf cycles and\s+(\d+) bfgs steps',s)[-1]),outward_C_minus_Si_A=list(map(float,signed)),final_atoms=[[i[0],*map(float,i[1:])] for i in b]);rows.append(row)
# Apparent surface energies against same cutoff, *different* k-grid shape; no convergence proof.
with zipfile.ZipFile(R/'github_solver/qe_run_46993699065.zip') as z:
    bulk=F(re.findall(r'!\s+total energy\s*=\s*([-\d.]+)',z.read('cut-40-k-4/scf.out').decode())[-1])
a=4.3596;area=a*a/math.sqrt(2)*1e-20;ry=13.605693122994*float(eV)
for row in rows:row['apparent_surface_energy_J_m2']=float(F(row['energy_Ry_exact'])-row['n_atoms']//2*bulk)*ry/(2*area)
change=[abs(rows[1]['outward_C_minus_Si_A'][i]-rows[0]['outward_C_minus_Si_A'][i]) for i in range(2)]
# Exact rational envelope from deliberately outward-rounded V10 witness/certificates.
prior=json.loads((R/'v10_contact.json').read_text());c=next(x for x in prior['uniform_gap_contact_certificates'] if x['dh_K']==5)
# Use safe decimal bounds for inputs and verify against V10 stored numbers.
km=F('.072');kt=F('.029367');dmin=F('23.095e-9');dmax=F('37.095e-9');alpha=F('3e-6');ell=F('1530e-9');delta=F(5)
assert float(km)>=prior['witness_geometry']['contraction'] and float(kt)>=c['contraction_upper']
Rh=F('1.5584e-5');Rc=F('2.1474e-5');assert float(Rh)<=c['Rh_max_m2K_W'] and float(Rc)<=c['Rc_max_m2K_W']
# Lipschitz of mechanical fixed point and of the optical area factor in maximum temperature norm.
Lgap=2*alpha*ell/(1-km);relative_s=2*Lgap/dmin
K=kt+delta*relative_s
# Simultaneous box self-map: |e| + worst compress + bend + thermal expansion.
# Safe outward rounding from archived geometry witness.
excursion=F('1e-9')+F('1e-9')+F('.286e-9')+alpha*ell*700
assert excursion<F('7e-9') and K<1
# Max gap increase that still lies within 2.837% relative optical attenuation at worst gap.
eps=F('.02837');assert float(eps)<=c['relative_optical_attenuation_budget_lower']
# rational witness rather than rounded sqrt: 0.53 nm is certified by a direct square comparison.
extra=F('.53e-9');att=1-(dmax/(dmax+extra))**2;assert att<eps
# absolute residual allowance after consuming this part of attenuation margin, conservatively.
# V10 margin m and eps=m/optical upper; take optical upper bound from ratios with outward slack.
margin=F(691);assert float(margin)<=c['target_14pct_signed_margin_lower_W_m2']
# 2.837% is a certified joint budget; cannot independently spend it twice.
contact={'scope':'V10 ideal Navier/support and local QS model; temperature-dependent gap; no actual full 3D Maxwell device', 'Rh_m2K_W':float(Rh),'Rc_m2K_W':float(Rc),'mechanical_contraction_upper':float(km),'thermal_fixed_gap_contraction_upper':float(kt),'gap_temperature_lipschitz_nm_per_K':float(Lgap*10**9),'relative_optical_lipschitz_per_K':float(relative_s),'coupled_temperature_contraction_upper':float(K),'coupled_temperature_contraction_exact':str(K),'gap_box_excursion_upper_nm':float(excursion*10**9),'gap_box_budget_nm':7,'gap_box_slack_nm':float((F('7e-9')-excursion)*10**9),'extra_positive_gap_nm_certified':float(extra*10**9),'extra_gap_optical_attenuation':float(att),'total_shared_attenuation_budget_lower':float(eps),'additional_material_attenuation_if_extra_gap':float(1-(1-eps)/(1-att)),'target14_signed_margin_without_new_loss_lower_W_m2':float(margin)}
out={'transport':transport,'surface':{'rows':rows,'bulk_reference_Ry':float(bulk),'rumpling_changes_A':change,'scope':'two finite slabs, one cutoff and k mesh; apparent energies not converged; not dynamical response'},'contact':contact}
(R/'v11_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'transport':{k:{a:b for a,b in v.items() if 'exact' not in a} if isinstance(v,dict) else v for k,v in transport.items() if 'exact' not in k},'surface':[{k:v for k,v in q.items() if k!='final_atoms'} for q in rows],'surface_change_A':change,'contact':contact},indent=2))
