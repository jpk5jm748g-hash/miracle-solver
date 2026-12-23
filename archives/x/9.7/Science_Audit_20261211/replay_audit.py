"""Read-only replay of 27 archived tests. Usage: python replay_audit.py original.zip."""
import sys,pathlib,zipfile,tempfile,shutil,subprocess,os,json,concurrent.futures,time
pairs='validate_R50_modal_cross:validate_modal_cross verify_R50_final:verify_final verify_R51_gaussian_ion:verify_gaussian_ion verify_R47:verify_07 verify_R49_reflection:verify_reflection verify_R49_jet_control:verify_jet_control verify_R49_uv_budget:verify_uv_budget verify_R42:verify_03 verify_R43:verify_control_lie_algebra verify_R44:verify_04 verify_R45:verify_05 verify_R46:verify_06 verify_R39:verify_filter verify_R40:verify verify_R41:verify_02 verify_R42_RF:verify_rf verify_R42_sensor:verify_sensor verify_R42_source:verify_source verify_R43_box_gate:verify_box_gate verify_R43_gaussian_boundary:verify_gaussian_boundary verify_R43_mp:verify_mp verify_R49_lie:verify_lie certify_R47_intervals:certify_intervals certify_R49_lie_modp:certify_lie_modp certify_R49_lie_jet_modp:certify_jet_lie_modp certify_R50_angular_aposteriori:certify_angular_aposteriori verify_R53_instrument:verify_instrument compute_R48_finite_electrodes:compute_finite_electrodes optimize_R43:optimize optimize_R50_one_port:optimize_one_port'
ALIASES=dict(x.split(':') for x in pairs.split())
def main():
 with tempfile.TemporaryDirectory() as tmp:
  root=pathlib.Path(tmp);src=root/'source';src.mkdir()
  with zipfile.ZipFile(sys.argv[1]) as z:
   for n in z.namelist():
    if n.startswith('Reproducibility/') and not n.endswith('/'):(src/pathlib.PurePosixPath(n).name).write_bytes(z.read(n))
  names=[x['script'] for x in json.loads((src/'regression_02.json').read_text())]
  for a,b in ALIASES.items():shutil.copy2(src/(b+'.py'),src/(a+'.py'))
  def run(pair):
   i,name=pair;wd=root/f'test{i}';shutil.copytree(src,wd);t=time.monotonic()
   try:
    p=subprocess.run([sys.executable,'-B',name],cwd=wd,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'},capture_output=True,text=True,timeout=10)
    return dict(script=name,mapped_script=ALIASES[pathlib.Path(name).stem]+'.py',status='PASS' if p.returncode==0 else 'FAIL',returncode=p.returncode,seconds=round(time.monotonic()-t,3),stdout=p.stdout[-1800:],stderr=p.stderr[-1800:])
   except subprocess.TimeoutExpired:return dict(script=name,status='TIMEOUT',seconds=round(time.monotonic()-t,3))
  with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:results=list(ex.map(run,enumerate(names)))
  print(json.dumps(results,indent=2))
if __name__=='__main__':main()
