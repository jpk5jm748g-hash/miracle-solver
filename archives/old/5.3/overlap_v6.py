"""Verify R=20 continuum resonant first-branch coupling, using rational bounds.
Requires only Python standard library and frozen candidate polynomials."""
from gap_v6 import *
from core_cert_v4 import verify as verify_core

def load():
 c=json.load(open(P/'core_candidate_v6.json'));ms=json.load(open(P/'mode_candidates_v6.json'))
 for m in ms:
  for key,l in [('a',m['l']),('b',m['l']+2)]:m[key][-1][2]=str(-F(l+1,c['R']**2)*F(m[key][-1][1]))
 cc=verify_core(c);assert F(cc['p_squared_upper'])<=1
 return c,ms,cc

def coupling(c,ms,g,eps):
 K,A=g;ss=list(map(F,c['nodes']));hs=[list(map(F,x)) for x in c['jets']]
 aa,bb,cc,dd=[[list(map(F,x)) for x in a] for a in (ms[0]['a'],ms[0]['b'],ms[1]['a'],ms[1]['b'])]
 # signed V components; overlap formula uses original BdG convention
 val_lo=F(0);val_hi=F(0)
 for i,(L,H) in enumerate(zip(ss,ss[1:])):
  d=H-L;s=[L,d];h=piece(L,H,hs[i],hs[i+1]);u,v,p,q=[piece(L,H,z[i],z[i+1]) for z in (aa,bb,cc,dd)]
  vv=mul(s,v);qq=mul(s,q);uv=scale(mul(u,vv),2)
  expr=mul(mul(s,h),add(mul(p,add(mul(u,u),uv)),mul(qq,add(mul(vv,vv),uv))))
  val=d*integ(expr);val_lo+=dn(val);val_hi+=up(val)
 # L2 normalization; numerator may be positive or negative, sign chosen by positive U.
 assert val_lo>0
 den_hi=up(K['normhi']*su(A['normhi']));den_lo=dn(K['normlo']*(su(A['normlo'])-F(1,D)))
 triallo=dn(val_lo/den_hi);trialhi=up(val_hi/den_lo)
 # resonance for fixed acoustic first branch and strictly increasing Kelvin first branch
 s0=K['k']**2;sm=s0-max(F(0),K['hi']-A['lo']/2);sp=s0+max(F(0),A['hi']/2-K['lo']);assert sm>0
 ds=max(s0-sm,sp-s0);dwK=max(abs(A['lo']/2-K['omega']),abs(A['hi']/2-K['omega']));dwA=max(abs(A['lo']-A['omega']),abs(A['hi']-A['omega']))
 shiftK=ds+dwK;shiftA=dwA
 assert K['gap']>shiftK and A['gap']>shiftA
 # normalized eigenvectors aligned with their positive trials
 dK=up(su(F(2))*(K['res']+shiftK)/(K['gap']-shiftK));dA=up(su(F(2))*(A['res']+shiftA)/(A['gap']-shiftA))
 supK=su(K['sup2']/K['normlo']);supA=su(A['sup2']/A['normlo']);trueA=su(A['hi']+1)
 # f-p <= eps; |B| <= 5 |a||u||v|; error from frozen trial core and normalized eigenvectors
 error=up(5*(eps*supA+dA*supK+2*supA*dK+2*supK*dK*dA+trueA*dK*dK))
 # Krein norm adjustment: J expectation changes by at most 2*L2 distance
 jklo=K['jmin']-2*dK;jalo=A['jmin']-2*dA
 jkhi=min(F(1),K['Jhi']/K['normlo']+2*dK);jahi=min(F(1),A['Jhi']/A['normlo']+2*dA)
 assert jklo>0 and jalo>0
 lower=dn(triallo-error);upper=up(trialhi+error)
 out=dict(slo=sm,shi=sp,klo=su(sm)-F(1,D),khi=su(sp),triallo=triallo,trialhi=trialhi,dK=dK,dA=dA,supK=supK,supA=supA,shiftK=shiftK,shiftA=shiftA,error=error,overlaplo=lower,overlaphi=upper,Kreinlo=dn(lower/(jkhi*su(jahi))) if lower>0 else lower,Kreinhi=up(upper/(jklo*(su(jalo)-F(1,D)))))
 return out
if __name__=='__main__':
 c,ms,cr=load();eps=F(cr['epsilon']);print('core',cr,flush=True)
 gs=[]
 for m in ms:
  g=verify(c,m,eps);gs.append(g);print({k:float(v) for k,v in g.items()},flush=True)
 out=coupling(c,ms,gs,eps);print('overlap',{k:float(v) for k,v in out.items()},flush=True)
 def conv(a):return {k:str(v) for k,v in a.items()}
 (P/'overlap_v6.json').write_text(json.dumps({'core':cr,'gaps':[conv(a) for a in gs],'overlap':conv(out)},indent=2)+'\n')
 assert out['overlaplo']>0,'no nonzero coupling certificate'
