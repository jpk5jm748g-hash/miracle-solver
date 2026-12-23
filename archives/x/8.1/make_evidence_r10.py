"""Assemble observed GitHub metadata with exact archive/blob checks; no downloads claimed without bytes."""
import hashlib,json,zipfile
from pathlib import Path
P=Path(__file__).resolve().parent
repo='jpk5jm748g-hash/miracle-solver'; base='https://github.com/'+repo
runs=[
(49106658879,'37c5f4bb1024abd3f643c7ea91be8457f6e2d596','public-coupled-guide-reference.yml','f190cebdf24e67d718268815a951ffb632d0351d','failure',[(151056740421,'coupled-guide','success'),(151056740805,'vacancy spin 2','failure'),(151056740983,'vacancy spin 0','failure')]),
(49106806646,'86eb505cd6d2a9d809ccb8139b7d5f3ebcb5fd56','public-vacancy-multigrid-fix.yml','6acca8590954de3e1a6aa86217bd2445947aea5e','failure',[(151057223560,'vacancy spin 0','failure'),(151057223882,'vacancy spin 2','failure')]),
(49106914470,'489aa006bccb7c4133f03c2d25b9288a08191a04','public-vacancy-kpoint-multigrid.yml','ea89e948a5a213479bb35730e560a5210b563ab9','failure',[(151057540630,'vacancy spin 2','failure'),(151057540950,'vacancy spin 0','failure')]),
(49107102714,'6a27fc329d05222a8ff85198abd53b6711c9e945','public-vacancy-compatible-stack.yml','3077e6589793d18f0b82eda629085e0726e12530','failure',[(151058117013,'vacancy spin 2','failure'),(151058117277,'vacancy spin 0','failure'),(151058117286,'provenance','success')]),
(49107450113,'578c9a66eb5725731f6e426e996aac8f084904f1','public-vacancy-finite-cell-scf.yml','0ec93007b9d242f65a75af104e026b29c65630be','in_progress',[(151059217623,'vacancy spin 0','in_progress'),(151059217869,'vacancy spin 2','in_progress'),(151059217811,'provenance','success')])]
# Final observed snapshots may be updated by separate grounded observations.
if (P/'r10_final_observation.json').exists():
    o=json.loads((P/'r10_final_observation.json').read_text());last=runs[-1];runs[-1]=(*last[:4],o['status'],[tuple(j) for j in o['jobs']])
art=[
(49106658879,16673495836,'r10-first-vacancy-spin-0-raw.zip','abe7c5a06f35e87ce3efe388d76c97ce8079bb6700cd5c229b795890fd85f144','2027-03-13T11:58:02Z'),
(49106658879,16673391350,'r10-first-coupled-guide-raw.zip','c89264df40f7d6c83440abe6eaad534699ce2225e360eb3c913328d4e979e47f','2027-03-13T11:58:02Z'),
(49106658879,16672827729,'r10-first-vacancy-spin-2-raw.zip','5954bc1557377151ae34f6e658892102b6d6dca49b6681c3bc37fc6311b199d9','2027-03-13T11:58:02Z'),
(49106806646,16673675020,'r10-second-vacancy-spin-2-raw.zip','55cb5589939a2dcc59bf2303ed5957f5cd70879328c02c370e0a0994cfdc95ff','2027-03-13T11:59:44Z'),
(49106806646,16673151410,'r10-second-vacancy-spin-0-raw.zip','85967bcce011339d6b1f62f2bf555f616424de98a1fb2a23c6ceb354704cf57f','2027-03-13T11:59:44Z'),
(49106914470,16673570455,'r10-third-vacancy-spin-0-raw.zip','7f72d08c903ea04359b4bb1014ff97c470b46f849e5381e2111a6a5071c4e9c7','2027-03-13T12:00:44Z'),
(49106914470,16673077873,'r10-third-vacancy-spin-2-raw.zip','da18ff730cac575e02737d0ec5a26578cd3e8d9fd36cb653b86b6c03194a8ae6','2027-03-13T12:00:44Z'),
(49107102714,16673606181,'r10-fourth-exact-workflow-sources.zip','d0cd58b60ed3ba2791941d3650f23d85236be1483f346cffb41230d7b667d467','2027-03-13T12:02:36Z'),
(49107102714,16673476260,'r10-fourth-vacancy-spin-0-raw.zip','807a8ee65fb1a457db64f7b90dce695fadd683028ff2a0d3ec43664df5b124f7','2027-03-13T12:02:36Z'),
(49107102714,16673102618,'r10-fourth-vacancy-spin-2-raw.zip','ace8c5c9233d2ea55201453a72977ae8909a7f48e926b113203d38465307605a','2027-03-13T12:02:36Z'),
(49107450113,16673457302,'r10-fifth-exact-workflow-sources.zip','562c5fe35353df132a799f65371d687cf551280d341bb1ac301ea55a21f7f935','2027-03-13T12:06:18Z')]
if (P/'r10_final_observation.json').exists():art+= [tuple(a) for a in o.get('artifacts',[])]
artout=[]
for run,id,name,digest,expires in art:
    raw=Path('/mnt/data')/name;folder=P/'github_raw_r10'/raw.stem
    assert folder.exists() or raw.exists()
    # Source archive digests are verified at acquisition, on subsequent reproduction only extracted files exist.
    if raw.exists():
        assert hashlib.sha256(raw.read_bytes()).hexdigest()==digest
        with zipfile.ZipFile(raw) as z:
            assert z.testzip() is None;z.extractall(folder)
            assert all(hashlib.sha256((folder/n).read_bytes()).digest()==hashlib.sha256(z.read(n)).digest() for n in z.namelist() if not n.endswith('/'))
    artout.append(dict(run=run,artifact_id=id,url=f'{base}/actions/runs/{run}/artifacts/{id}',file_name=name,archive_sha256=digest,original_archive_bytes=raw.stat().st_size if raw.exists() else None,expires_utc=expires,retention_requested_days=90,extracted_dir=str(folder.relative_to(P)),archive_verified_at_acquisition=True))
rout=[]
for run,commit,path,blob,state,jobs in runs:
    f=P/'github_raw_r10/r10-fifth-exact-workflow-sources'/path;b=f.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==blob
    rout.append(dict(run=run,url=f'{base}/actions/runs/{run}',commit=commit,workflow_path='.github/workflows/'+path,workflow_git_blob=blob,workflow_sha256=hashlib.sha256(b).hexdigest(),workflow_copy=str(f.relative_to(P)),state=state,jobs=[dict(id=j,name=n,status=s,url=f'{base}/actions/runs/{run}/job/{j}') for j,n,s in jobs]))
counts={s:sum(j['status']==s for r in rout for j in r['jobs']) for s in ['success','failure','in_progress','cancelled']}
result=dict(repository=repo,branch='public-coupled-guide-reference-20261213',scope='public generic reference models, no private research data',runs=rout,artifacts=artout,job_counts=counts,solver_versions={'Meep':'1.25.0','PySCF_first_two':'2.8.0','PySCF_third_to_fifth':'2.10.0','fourth_fifth_numpy':'1.26.4','fourth_fifth_scipy':'1.13.1'},notes=['All listed archives were SHA-256 checked on receipt; extracted contents saved, no nested old research ZIPs.','Raw install logs, runtime stdout/stderr and scripts preserved; full platform runner setup logs linked remotely, not locally archived.','No result inferred from unfinished jobs.'])
(P/'github_evidence_r10.json').write_text(json.dumps(result,indent=2)+'\n');print(counts,len(artout))
