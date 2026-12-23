"""Uniform passive-load perturbation budget and pulse-envelope ceiling.
Exact decimal arithmetic for declared finite-matrix and pulse models, not physical calibration.
"""
from fractions import Fraction as Q
from pathlib import Path
import sympy as S,json
D=Path(__file__).resolve().parents[1]/'data'; R=lambda x:S.Rational(str(x));I=S.I
rows=[]
for div in [32,64]:
    d=json.loads((D/f'r10_fullport_{div}.json').read_text());K=S.Matrix([[R(z[0])+I*R(z[1]) for z in row] for row in d['K']]);A=-(K[1:,1:]-K[1:,1:].H)/(2*I);m=R('.65');B=R('3.2');fac=R(d['fac']);H=A-m*S.eye(2)
    assert S.re(H[0,0])>0 and S.simplify(H.det())>0
    for x in [K[1:,0],K[0,1:].H]:assert S.simplify((x.H*x)[0])<B**2
    for delta in map(R,['.001','.005','.01','.02','.05','.1']):
        err=S.simplify(fac*delta*(1+(2*B+delta)/(m-delta)+B**2/(m*(m-delta))))
        rows.append(dict(grid=d['grid'],matrix_error=float(delta),uniform_response_error_cm=float(err),exact=str(err)))
# Photon-counting upper envelope in the imposed one-net-photon-per-stage pulse cycle;
# actual duty, current, voltage and efficiency remain unknown.
geo=json.loads((D/'r11_design.json').read_text());out=[]
for g in geo['geometry']:
    mid='MIDIR' in g['cell'];tag='midIR' if mid else 'THz';N=60 if mid else 263
    # exact SI h,c,e; MIR wavelength is R5 rounded reference (not a physical frequency certification)
    E=Q('6.62607015e-34')*Q(299792458)/(Q('1.602176634e-19')*Q('5.08653e-6')) if mid else Q('.016875');V=Q(35 if mid else 20);Iguard=Q(g['current_guard_exact'])
    for t in geo['thermal']:
        if t['tag']!=tag:continue
        duty=Q(t['max_duty_exact']);Pmax=N*E*Iguard*duty;out.append(dict(cell=g['cell'],property_box=t['relative_material_box'],photon_energy_eV=float(E),duty=float(duty),peak_power_ceiling_W=float(N*E*Iguard),average_optical_ceiling_W=float(Pmax),average_optical_ceiling_exact=str(Pmax),WPE_ceiling_at_compliance=float(N*E/V),scope='one net photon per stage, rectangular current-limited pulse and chosen comparison-screen duty; not actual output'))
(D/'r11_interface.json').write_text(json.dumps(dict(port_error=rows,pulse_photon_ceiling=out),indent=2));print('uniform port sensitivity',rows);print('nominal primary power ceilings',*[x for x in out if x['cell'] in ['R11_THZ_14x250','R11_MIDIR_12x3000'] and x['property_box']==0],sep='\n')
