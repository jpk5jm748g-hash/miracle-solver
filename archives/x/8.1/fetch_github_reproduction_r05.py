"""Fetch exact public workflow source by immutable commit and validate Git blob SHA.
Optional --logs: retrieve job logs using an existing GITHUB_TOKEN (never stored).
No Actions dispatch, billing changes or credential generation is performed.
"""
import argparse,hashlib,json,os,pathlib,urllib.request
parser=argparse.ArgumentParser();parser.add_argument('--logs',action='store_true');args=parser.parse_args()
base=pathlib.Path(__file__).resolve().parent;data=json.loads((base/'github_evidence_r05.json').read_text());repo=data['repository'];out=base/'github_reproduction_r05';out.mkdir(exist_ok=True)
for run in data['runs']:
    url=f'https://raw.githubusercontent.com/{repo}/{run["commit"]}/{run["workflow"]}'
    content=urllib.request.urlopen(url,timeout=30).read()
    assert hashlib.sha1(b'blob '+str(len(content)).encode()+b'\0'+content).hexdigest()==run['blob']
    (out/f'{run["commit"][:12]}-{pathlib.Path(run["workflow"]).name}').write_bytes(content)
    if args.logs:
        headers={'Accept':'application/vnd.github+json','User-Agent':'QPIC-reproduction'}
        if os.environ.get('GITHUB_TOKEN'):headers['Authorization']='Bearer '+os.environ['GITHUB_TOKEN']
        for j in run['jobs']:
            req=urllib.request.Request(f'https://api.github.com/repos/{repo}/actions/jobs/{j["id"]}/logs',headers=headers)
            (out/f'job-{j["id"]}.log').write_bytes(urllib.request.urlopen(req,timeout=30).read())
print('Verified workflow blob hashes; fetched logs only if explicitly requested.')
