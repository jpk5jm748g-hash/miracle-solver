#!/usr/bin/env python3
"""Collect the CERTIFIED / FAILED / SHARDMAX lines of all other jobs of this run (from their logs,
via the Actions API) and print one summary.  For the Dyson shards, the certified global upper bound
for a configuration is the maximum of its shard maxima, valid only if every shard of it succeeded."""
import json, os, re, subprocess, sys
repo = os.environ['GITHUB_REPOSITORY']; runs = (os.environ.get('RUN_IDS') or os.environ['GITHUB_RUN_ID']).split()
def api(path, raw=False):
    out = subprocess.run(['gh', 'api', '-H', 'Accept: application/vnd.github+json'] + (['--allow-escape-sequences'] if raw else []) + [path], capture_output=True, text=True)
    if out.returncode:
        print('  [api error]', path, out.stderr.strip()[:300]); return None
    return out.stdout if raw else json.loads(out.stdout)
jobs = []
for run in runs:
    page = 1; got = 0
    while True:
        j = api(f'repos/{repo}/actions/runs/{run}/jobs?per_page=100&page={page}')
        if not j or not j['jobs']: break
        for x in j['jobs']: x['name'] = f"run {run} / {x['name']}"
        jobs += j['jobs']; got += len(j['jobs']); page += 1
        if got >= j['total_count']: break
shard = {}
for job in sorted(jobs, key=lambda x: x['name']):
    if job['name'].split(' / ')[-1].startswith('aggregate') or job['status'] != 'completed': continue
    print(f"===== {job['name']}: {job['conclusion']}")
    log = api(f"repos/{repo}/actions/jobs/{job['id']}/logs", raw=True) or ''
    for line in log.splitlines():
        line = re.sub(r'^\S+Z ', '', line)
        if line.startswith(('CERTIFIED', 'FAILED')): print('   ', line[:600])
        m = re.match(r'SHARDMAX N_A=(\d+) N_X=(\d+) N=(\d+) shard=(\d+)/(\d+) max=(\S+) ceil1e12=(\d+)', line)
        if m:
            key = m.group(1, 2, 3); ns = int(m.group(5))
            shard.setdefault(key, {'n': ns, 'got': {}})['got'][int(m.group(4))] = int(m.group(7))
print('===== Dyson upper bounds for F* (2.2.167)')
for key, v in sorted(shard.items()):
    if len(v['got']) == v['n']:
        print(f"CERTIFIED: F* <= {max(v['got'].values())}e-12 (N_A={key[0]}, N_X={key[1]}, N={key[2]}; max over all {v['n']} shards, rounded up)")
    else:
        print(f"INCOMPLETE: N_A={key[0]} N_X={key[1]} N={key[2]}: only shards {sorted(v['got'])} of {v['n']} reported")
