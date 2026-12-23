"""Analyze original GitHub artifacts (not a new external solver run)."""
from pathlib import Path
import json, hashlib
import numpy as np
P=Path(__file__).resolve().parent
b=(P/'public-bidirectional-port.yml').read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()=='a567c66c6e6e39bcde62516b66b6a762d65be4ea'
d=json.loads((P/'github_raw_r09/ports/ports.json').read_text()); assert d['commit']=='24518c8ae7f932626fb6d08156e9688cb08e3ce8'
out=[]
for r in d['rows']:
    if r['kind']=='dipole':
        a=np.array(r['right_modes'])[:,0];b=np.array(r['left_modes'])[:,0];total=np.array(r['total']);f=(a+b)/total
        assert np.all((f>=0)&(f<=1)); assert all(x[0]>0 for x in r['right_kdom']) and all(x[0]<0 for x in r['left_kdom'])
        out.append(dict(res=r['res'],aperture=r['aperture'],beta=f.tolist(),max_outgoing_relative_discrepancy=float(max(abs(a-b)/np.maximum(a,b))),flux_symmetry=max(r['symmetry_flux_error'])))
    else:guided_error=max(abs(1-np.array(r['right_net_ratio'])))
D=dict(scope='actual returned raw Meep output; outgoing axes fixed; diagnostics not certified continuum error bounds',dipole=out,guided_calibration_error=float(guided_error),max_outgoing_relative_discrepancy=max(r['max_outgoing_relative_discrepancy'] for r in out),max_delta_r24_r40=float(np.max(abs(np.array(out[0]['beta'])-np.array(out[2]['beta'])))),max_delta_r32_aperture=float(np.max(abs(np.array(out[1]['beta'])-np.array(out[3]['beta'])))))
(P/'r09_ports_diagnostics.json').write_text(json.dumps(D,indent=2)+'\n')
rows=[]
for line in (P/'github_raw_r09/defect/defect.log').read_text().splitlines():
    if line.startswith('ROW '):rows.append(json.loads(line[4:]))
assert len(rows)==2 and all(r['converged'] and r['n']==2 for r in rows)
E=dict(scope='original solver stdout from downloaded GitHub artifacts; whole runner logs referenced separately',repository='jpk5jm748g-hash/miracle-solver',run=48934356103,run_conclusion='cancelled',commit=d['commit'],workflow_blob_sha1='a567c66c6e6e39bcde62516b66b6a762d65be4ea',run_url='https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48934356103',jobs=[dict(job=150503961348,solver='Meep 1.25.0 (Debian package 1.25.0-2)',conclusion='success',artifact=16599268731,archive_sha256='cca427fe4e597e0d432fe55b7737046fdbe9504eb4fe58c4c358fa4ec04e0262',archive_bytes=4730,expires_at='2027-03-12T05:06:07Z',actual_raw_files=['github_raw_r09/ports/ports.json','github_raw_r09/ports/ports.log']),dict(job=150503961657,solver='PySCF 2.8.0',conclusion='cancelled',timeout_minutes=10,runner_error='The operation was canceled.',artifact=16598714725,archive_sha256='4b41182220adcc1f0ac6b0775789027ddeb2c6ba369c40b0a1cbdf9eb07436de',archive_bytes=541,expires_at='2027-03-12T05:06:07Z',actual_raw_files=['github_raw_r09/defect/defect.log','github_raw_r09/defect/versions.txt'],completed_rows=rows,completed_spin_free_difference_Ha=rows[1]['free_Ha']-rows[0]['free_Ha'],three_by_three_result=None)],retention_days_requested=90,archive_digests_verified_at_download=True,source_reconstructed_and_git_blob_verified=True,raw_solver_outputs_downloaded=True,full_runner_logs_not_locally_archived=True)
(P/'github_evidence_r09.json').write_text(json.dumps(E,indent=2)+'\n');print(json.dumps(D,indent=2))
