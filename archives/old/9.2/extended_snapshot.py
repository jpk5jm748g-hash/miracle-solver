from snapshot_gate import *
if __name__=='__main__':
 b=setup(24);r=[];ds=[]
 for keep,sub in [(10,64),(10,128),(16,128)]:
  pr,di=project(b,keep);rr=simulate(pr,.05501,41,sub);ds.append(dict(keep=keep,sectors=di));r.append(dict(keep=keep,**rr));print(r[-1],flush=True)
  Path('extended_snapshot_results.json').write_text(json.dumps(dict(diagnostics=ds,results=r,scope='numerical projection/time convergence; not rigorous residual certificate'),indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else x))
