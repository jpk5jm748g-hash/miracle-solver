"""Independent R12 certificate and downloaded artifact checks (no refitting)."""
import json,hashlib,zipfile,math
from fractions import Fraction as Q
from pathlib import Path
import sympy as s
P=Path(__file__).resolve().parents[1];D=P/'data';F=P/'fabrication';G=P/'logs/r12/github';I=s.I;R=lambda x:s.Rational(str(x))
a=json.loads((D/'r12_certificates.json').read_text());n=0
for row in a['affine']:
 d=json.loads((D/f"r10_fullport_{32 if row['grid']==961 else 64}.json").read_text());K=s.Matrix([[R(v[0])+I*R(v[1]) for v in line] for line in d['K']]);W=s.re((K-K.H)/(2*I));assert W[1,1]<0 and W[1:,1:].det()>0
 x,y=s.symbols('x y',real=True);v=s.Matrix([1,(x+y)/2,x-y]);f=s.expand(R(d['fac'])*(v.T*W*v)[0]);H=s.hessian(f,(x,y));assert H[0,0]<0 and H.det()>0
 for r in row['cases']:
  l,h,b,t=map(s.Rational,r['box']);lb,ub=map(s.Rational,[r['lower_exact'],r['upper_exact']]);p,q=map(s.Rational,r['maximizer']);assert l<=p<=h and b<=q<=t and f.subs({x:p,y:q})==ub
  # Concavity: first-order inequality at certified maximum proves global upper.
  fx=s.diff(f,x).subs({x:p,y:q});fy=s.diff(f,y).subs({x:p,y:q});corners=[(u,w) for u in (l,h) for w in (b,t)];assert max(fx*(u-p)+fy*(w-q) for u,w in corners)<=0
  assert min(f.subs({x:u,y:w}) for u,w in corners)==lb
  if r['tolerance_period']<=.1:assert ub<0
  n+=1
assert n==20
base=json.loads((F/'r11_design.json').read_text());thermal=json.loads((D/'r11_design.json').read_text())['thermal']
for g,r in zip(base['review_cells'],a['geometry']):
 assert g['cell']==r['cell'];assert Q(r['Rsheet_g_upper_exact'])*(Q(str(g['length_um']))*Q('1e-6'))**2==3
 E=Q(r['pulse_energy_exact']);C=Q(r['C_budget_exact']);L=Q(r['L_budget_exact']);V=Q(str(r['compliance_V']));J=Q(g['current_guard_exact']);assert C*V**2/2==E/40 and L*J**2/2==E/40
for r in a['schedule']:
 mid='MIDIR' in r['cell'];ts=Q(275 if mid else 77);b=Q(125 if mid else 73);t=next(x for x in thermal if x['tag']==('midIR' if mid else 'THz') and x['relative_material_box']==r['relative_material_box']);U=Q(t['U_exact']);mt=Q(t['peak_exact'])-ts-U*Q('.0001');d=Q(str(r['duty_cap']));g=next(x for x in base['review_cells'] if x['cell']==r['cell']);x=Q(r['max_average_current_exact'])/Q(g['current_guard_exact'])/d
 assert 0<x<=1 and x*(mt+U*d)<=b and (x==1 or x*(mt+U*d)==b)
assert len(a['schedule'])==54 and len(a['geometry'])==6
r=json.loads((D/'r12_localized_8.json').read_text());assert r['grid']==241 and abs(r['neutrality'])<1e-9 and r['stationary_defect']<2e-12 and abs(r['terminal_balance_A'])<1e-15
assert all(v['converged'] and v['energy_meV']==18 and v['work_gain_cm']<0 for v in r['rows'].values());assert max(v['continuity_abs'] for v in r['rows'].values())>.01 # deliberately record defect, no conservation claim
m=json.loads((G/'run_manifest.json').read_text());z=G/'attempt1.zip';assert hashlib.sha256(z.read_bytes()).hexdigest()==m['artifact_sha256'];assert zipfile.ZipFile(z).testzip() is None
for line in (G/'open_flux/SHA256SUMS').read_text().splitlines():
 sha,p=line.split(maxsplit=1);assert hashlib.sha256((G/'open_flux'/p).read_bytes()).hexdigest()==sha
r=json.loads((G/'open_flux/result.json').read_text());assert len(r['rows'])==3
for x in r['rows']:
 for a,b,err in zip(x['inner'],x['outer'],x['relative_shell_flux_error']):assert a>0 and b>0 and abs(abs(a-b)/max(abs(a),abs(b))-err)<1e-12
assert max(r['rows'][-1]['relative_shell_flux_error'])<.08 and max(r['rows'][0]['relative_shell_flux_error'])>.08
print('PASS: 20 exact affine boxes, 6 sheet/energy allocations, 54 exact duty screens, 241-point numerical iteration with explicit continuity defect, original external artifact and five inner checksums, 15 shell diagnostics. No physical device validation.')
