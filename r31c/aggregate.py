#!/usr/bin/env python3
"""Collect CERTIFIED / FAILED / SUMMARY lines of all other jobs of this run from their logs (Actions API)."""
import json, os, re, subprocess
repo=os.environ['GITHUB_REPOSITORY']; runs=(os.environ.get('RUN_IDS') or os.environ['GITHUB_RUN_ID']).split()
def api(path, raw=False):
    out=subprocess.run(['gh','api','-H','Accept: application/vnd.github+json']+(['--allow-escape-sequences'] if raw else [])+[path],capture_output=True,text=True)
    if out.returncode: print('  [api error]',path,out.stderr.strip()[:300]); return None
    return out.stdout if raw else json.loads(out.stdout)
jobs=[]
for run in runs:
    page=1
    while True:
        j=api(f'repos/{repo}/actions/runs/{run}/jobs?per_page=100&page={page}')
        if not j or not j['jobs']: break
        jobs+=j['jobs']; page+=1
        if len(jobs)>=j['total_count']: break
for job in sorted(jobs,key=lambda x:x['name']):
    if job['name'].startswith('aggregate') or job['status']!='completed': continue
    print(f"===== {job['name']}: {job['conclusion']}")
    log=api(f"repos/{repo}/actions/jobs/{job['id']}/logs",raw=True) or ''
    for line in log.splitlines():
        line=re.sub(r'^\S+Z ','',line)
        if line.startswith(('CERTIFIED','FAILED','SUMMARY','elapsed_s','G90')): print('   ',line[:900])
