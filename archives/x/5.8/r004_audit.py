"""Recalculate quantities from the recovered RESULT payloads; no new SCF."""
from pathlib import Path
import json, math
P=Path(__file__).resolve().parent
HARTREE_EV=27.211386245981; A0_A=0.529177210544; EV_J=1.602176634e-19
AMU=1.66053906892e-27; C_CM=29979245800.
rows=[json.loads(s.split(' RESULT ',1)[1]) for s in (P/'r004_recovered_log.txt').read_text().splitlines() if ' RESULT {' in s]
dia=[x for x in rows if 's' in x]; na=[x for x in rows if 'phase' in x]
assert len(dia)==16 and len(na)==6 and all(x['converged'] for x in rows)
assert len({(x['s'],x['nk'],x['mesh'],x['basis'],x['dx_A']) for x in dia})==16
D=[]
for s in [1.,.9]:
    def at(nk=2,mesh=35,basis='gth-szv',dx=0.):return next(x for x in dia if (x['s'],x['nk'],x['mesh'],x['basis'],x['dx_A'])==(s,nk,mesh,basis,dx))
    b=at(); e0=b['energy_Ha']; gap=b['sample_gap_Ha'];
    curv={}; symmetry={}
    for h in [.01,.02]:
        e1=at(dx=h)['energy_Ha']; e2=at(dx=-h)['energy_Ha']
        curv[str(h)]=(e1+e2-2*e0)*HARTREE_EV/h**2
        symmetry[str(h)]=abs(e1-e2)
    rich=(4*curv['0.01']-curv['0.02'])/3
    # Optical mode at Gamma for two equal masses; conditional on exact translation/cubic symmetry.
    wave=lambda K:math.sqrt(2*K*EV_J/1e-20/(12*AMU))/(2*math.pi*C_CM)
    rec={'s':s,'mesh27_to35_energy_abs_Ha':abs(at(mesh=27)['energy_Ha']-e0),
        'k2_to3_energy_delta_Ha':at(nk=3)['energy_Ha']-e0,
        'szv_to_dzvp_energy_delta_Ha':at(basis='gth-dzvp')['energy_Ha']-e0,
        'gap_szv_eV':gap*HARTREE_EV,'gap_dzvp_eV':at(basis='gth-dzvp')['sample_gap_Ha']*HARTREE_EV,
        'k3_gap_eV':at(nk=3)['sample_gap_Ha']*HARTREE_EV,
        'curvature_eV_A2':curv,'richardson_curvature_eV_A2':rich,'indicative_optical_wavenumber_cm-1':wave(rich),
        'symmetry_residual_Ha':symmetry,'indicative_mode_ZPE_eV':.5*wave(rich)*1.239841984332e-4}
    D.append(rec)
# Secants of the same fixed-cell electronic branch; neither EOS nor transition-pressure estimate.
sec=[]
for nk,mesh,basis in [(2,27,'gth-szv'),(2,35,'gth-szv'),(3,35,'gth-szv'),(2,35,'gth-dzvp')]:
    a,b=[next(x for x in dia if (x['s'],x['nk'],x['mesh'],x['basis'],x['dx_A'])==(s,nk,mesh,basis,0.)) for s in [1.,.9]]
    de=(b['energy_Ha']-a['energy_Ha'])*HARTREE_EV
    dv=(a['volume_bohr3']-b['volume_bohr3'])*A0_A**3
    sec.append(dict(nk=nk,mesh=mesh,basis=basis,delta_energy_eV_cell=de,mean_negative_secant_GPa=de/dv*160.2176634))
N=[]
for v in [38.,20.,12.]:
    a,b=[next(x for x in na if x['volume_A3']==v and x['phase']==p) for p in ['bcc','fcc']]
    for r in [a,b]:assert abs(r['energy_Ha']-.01*r['entropy']-r['free_energy_Ha'])<1e-12
    N.append(dict(volume_A3=v,fcc_minus_bcc_free_energy_eV=(b['free_energy_Ha']-a['free_energy_Ha'])*HARTREE_EV))
na_sec=[]
for p in ['bcc','fcc']:
    a,b,c=[next(x for x in na if x['volume_A3']==v and x['phase']==p) for v in [38.,20.,12.]]
    for x,y in [(a,b),(b,c)]:
        na_sec.append(dict(phase=p,interval_A3=[x['volume_A3'],y['volume_A3']],secant_GPa=(y['free_energy_Ha']-x['free_energy_Ha'])*HARTREE_EV/(x['volume_A3']-y['volume_A3'])*160.2176634))
result=dict(source='R003 GitHub log RESULT payloads; 22 converged SCF points, both workflows failed final metadata step',raw_diamond=dia,raw_sodium=na,diamond_audit=D,diamond_secants=sec,sodium_comparisons=N,sodium_secants=na_sec,sodium_sigma_Ha=.01,sodium_electronic_temperature_K=.01*HARTREE_EV/8.617333262e-5)
(P/'r004_dft_audit.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if not k.startswith('raw')},indent=2))
