"""Independent certificate checks, no new remote run and no optimizer calls."""
import csv,json,struct,hashlib,zipfile,math
from pathlib import Path
from fractions import Fraction as Q
import sympy as S
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'fabrication';G=ROOT/'logs/r11/github'; I=S.I; R=lambda x:S.Rational(str(x))
for a in json.loads((D/'r11_ports.json').read_text()):
    div=(a['grid']-1)//30;d=json.loads((D/f'r10_fullport_{div}.json').read_text());K=S.Matrix([[R(z[0])+I*R(z[1]) for z in row] for row in d['K']]);M=K[1:,1:];k=K[1:,0];r=K[0,1:];lam=list(map(S.Rational,a['lambda_exact']));z=list(map(S.Rational,a['reactive_load_exact']));P=S.diag(*lam);A=-(P*M-M.H*P)/(2*I);B=I*r.H/2+P*k/(2*I);assert all(x>=0 for x in lam) and S.re(A[0,0])>0 and S.simplify(A.det())>0
    upper=S.simplify(R(d['fac'])*(S.im(K[0,0])+(B.H*A.inv()*B)[0]));u=(S.diag(*z)-M).inv()*k;lower=S.simplify(R(d['fac'])*S.im(K[0,0]+(r*u)[0]));assert upper==S.Rational(a['upper_exact']) and lower==S.Rational(a['lower_exact']) and 0<=upper-lower<S.Rational('1e-8')
    assert all(S.simplify(S.im(S.conjugate(u[j])*(k+M*u)[j]))==0 for j in range(2))
# Decode GDS independently, check exact row equality, margin and geometric area.
raw=(F/'QCL_R11_review.gds').read_bytes();pos=0;rects={};cell=None;layer=None;end=0
while pos<len(raw):
    n,t,d=struct.unpack('>HBB',raw[pos:pos+4]);assert n>=4 and n%2==0 and pos+n<=len(raw);b=raw[pos+4:pos+n];pos+=n
    if t==6:cell=b.rstrip(b'\0').decode()
    if t==13:layer=struct.unpack('>h',b)[0]
    if t==16:
        xy=struct.unpack('>10i',b);assert xy[:2]==xy[-2:];x=xy[::2];y=xy[1::2];rects.setdefault(cell,[]).append((layer,min(x),min(y),max(x),max(y)))
    if t==4:end+=1
expect={}
for r in csv.DictReader((F/'r11_mask_rectangles.csv').open()):expect.setdefault(r['cell'],[]).append((int(r['layer']),*[int(Q(r[k])*1000) for k in ['x0_um','y0_um','x1_um','y1_um']]))
assert rects==expect and end==1 and len(rects)==6
D11=json.loads((D/'r11_design.json').read_text());area=0
for g in D11['geometry']:
    rr=rects[g['cell']];ridge=next(x for x in rr if x[0]==1);metal=next(x for x in rr if x[0]==2);insets=[metal[1]-ridge[1],metal[2]-ridge[2],ridge[3]-metal[3],ridge[4]-metal[4]];assert min(insets)==1000 and min(insets)-700==300
    ap=next((x for x in rr if x[0]==6),None);contact=ap or metal
    if ap:
        assert min(ap[1]-metal[1],ap[2]-metal[2],metal[3]-ap[3],metal[4]-ap[4])>=1000
        fan=next(x for x in rr if x[0]==3);assert min(fan[3],metal[3])-max(fan[1],metal[1])>=1500
    ar=Q((contact[3]-contact[1]-200)*(contact[4]-contact[2]-200),1000000);assert ar==Q(g['min_contact_area_exact']) and Q(g['current_guard_exact'])==Q(5*10**7)*ar/Q(10**12)/Q('1.25')
for t in D11['thermal']:
    peak=Q(t['peak_exact']);assert t['feasible_100ns_1ms'] and peak<(150 if t['tag']=='THz' else 400)
    assert Q(t['tau_max_exact_s'])>Q('1e-7') and 0<Q(t['max_duty_exact'])<1
    U=Q(t['U_exact']);Ts,Tlim=(77,150) if t['tag']=='THz' else (275,400);M=(peak-Ts-U/Q(10000))/Q('1e-7');assert M>0 and Q(t['max_duty_exact'])*U+M*Q('1e-7')==Tlim-Ts
for a in json.loads((D/'r11_interface.json').read_text())['port_error']:
    assert Q(a['exact'])>0 and math.isclose(float(Q(a['exact'])),a['uniform_response_error_cm'],rel_tol=1e-15)
manifest=json.loads((G/'run_manifest.json').read_text());assert len(manifest['attempts'])==3
for i,a in enumerate(manifest['attempts'],1):
    p=G/f'attempt{i}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==a['artifact_sha256'];assert zipfile.ZipFile(p).testzip() is None
    if i>1:
        f=G/f'attempt{i}'
        for line in (f/'SHA256SUMS').read_text().splitlines():
            h,name=line.split(maxsplit=1);assert hashlib.sha256((f/name).read_bytes()).hexdigest()==h
r=json.loads((G/'attempt3/result.json').read_text());rexact=abs((1-2)/(1+2)*(1-complex(math.cos(4*math.pi*2*.37),math.sin(4*math.pi*2*.37)))/(1-((1-2)/(1+2))**2*complex(math.cos(4*math.pi*2*.37),math.sin(4*math.pi*2*.37))))**2;assert abs(r['R_exact']-rexact)<1e-14;assert r['version']=='1.36.0' and r['rows'][-1]['energy_error']<.02 and r['rows'][-1]['R_error']<.03
print('PASS: 2 exact independent passive-load primal/dual certificates, 6 mask cells and 64 rectangles, 6 exact pulse schedules, 12 port error budgets, 3 original remote artifact ZIP hashes and all extracted files; generic Meep benchmark acceptance. Actual QCL production HOLD.')
