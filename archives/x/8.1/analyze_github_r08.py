from pathlib import Path
import hashlib,json,numpy as np
P=Path(__file__).resolve().parent
z=json.loads((P/'github_evidence_r08.json').read_text())
for run in ['run_1','run_2']:
    rec=z[run];b=(P/rec['workflow']).read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==rec['git_blob']
rows=z['run_2']['rows']
refs=[]
for a in rows:
    if a['kind']!='dipole':continue
    R=np.array(a['right_modes']);L=np.array(a['left_modes']);Ptot=np.array(a['total']);rflux=np.array(a['right_flux']);lflux=np.array(a['left_flux'])
    # Valid exact reflection identifies both outward modes; a numerical estimate from the right alone.
    # Do not silently replace the two-monitor results or assert convergence.
    refs.append(dict(res=a['res'],pml=a['pml'],duration=a['duration'],transverse_mirror=a['transverse_mirror'],direct_two_monitor=a['guided_fraction'],right_reflection_estimate=(2*R[:,0]/Ptot).tolist(),left_right_flux_max_relative=float(np.max(abs((rflux+lflux)/rflux))),left_right_outgoing_mode_max_relative=float(np.max(abs((R[:,0]-L[:,1])/R[:,0])))))
cal=max(abs(v-1) for a in rows if a['kind']=='guided' for v in a['ratio_right_net'])
df=z['run_1']['defect'];initial_max=max(v for a in z['run_1']['waveguide']['rows'] for v in a['guided'])
out=dict(guided_input_right_net_max_relative_error=cal,first_symmetry_workflow_max_raw_ratio=initial_max,dipole_rows=refs,spin_difference_eV=df['constrained_spin_difference_Ha']*27.211386245988,buckling_curvature_eV_A2=df['buckling_curvature_Ha_A2']*27.211386245988)
(P/'r08_external_diagnostics.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
