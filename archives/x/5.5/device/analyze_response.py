"""Offline calibrated matrix inversion; never controls instruments.
Input JSON: B,C,Y (2x2 real or complex encoded [real,imag] per entry),
errors {B,C,Y} spectral norm bounds in a consistent normalization.
Equilibrium flag is an operator statement, not inferred from the data.
Floating point screening; exact synthetic certificate is verify_r10.py.
"""
import argparse,json,sys
import numpy as np

def matrix(a):
 x=np.asarray(a,dtype=float)
 if x.shape==(2,2,2):return x[:,:,0]+1j*x[:,:,1]
 if x.shape!=(2,2):raise ValueError('Expected 2x2 matrix or 2x2x2 real/imag pairs')
 return x.astype(complex)
def enc(a):return [[[float(z.real),float(z.imag)] for z in row] for row in a]
def analyze(d):
 B,C,Y=[matrix(d[k]) for k in ('B','C','Y')];eB,eC,eY=[float(d['errors'][k]) for k in ('B','C','Y')]
 if not all(np.isfinite(v) and v>=0 for v in (eB,eC,eY)) or not all(np.isfinite(x).all() for x in (B,C,Y)):raise ValueError('Invalid values')
 norm=lambda A:float(np.linalg.norm(A,2));smin=lambda A:float(np.linalg.svd(A,compute_uv=False)[-1])
 sb,sc=smin(B)-eB,smin(C)-eC
 if min(sb,sc)<=0:return {'state':'UNRESOLVED','reason':'rank not certified'}
 X=np.linalg.solve(C,Y)@np.linalg.inv(B)
 dx=(eY+norm(X)*(eC*norm(B)+norm(C)*eB+eC*eB))/(sb*sc)
 sx=smin(X)
 out={'state':'RESPONSE_SCREENING_ONLY','chi_hat':enc(X),'chi_error_upper_float':dx,'sigma_min_B_lower_float':sb,'sigma_min_C_lower_float':sc}
 if sx<=dx:out['reason']='inverse response not certified';return out
 H=np.linalg.inv(X);dh=dx/(sx*(sx-dx));out.update(H_hat=enc(H),H_error_upper_float=dh)
 if d.get('isothermal_equilibrium_calibrated',False):
  sym=(H+H.conj().T)/2;asym=norm(H-sym)
  # A true static Hessian must be real symmetric. Include imaginary part in screening.
  Hr=sym.real; extra=norm(H-Hr);evals=np.linalg.eigvalsh(Hr);budget=dh+extra
  out.update(static_symmetry_residual_float=extra,eigenvalue_intervals_float=[[float(x-budget),float(x+budget)] for x in evals],state='STATIC_HESSIAN_SCREENING_ONLY')
  out['classification']='locally positive' if evals[0]>budget else ('negative curvature of specified reference' if evals[0]<-budget else 'unresolved')
  out['note']='Constrained curvature, not decoupled microscopic electronic susceptibility. No spontaneous or first-order phase conclusion.'
 else:out['note']='No static thermodynamic classification; complex response only.'
 return out
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('input',nargs='?');p.add_argument('--selftest',action='store_true');a=p.parse_args()
 if a.selftest:
  H=np.array([[1.2,-.6],[-.6,2.]]);B=np.array([[1.,.12],[.2,.9]]);C=np.array([[.95,.12],[.1,1.05]])
  d={'B':B.tolist(),'C':C.tolist(),'Y':(C@np.linalg.inv(H)@B).tolist(),'errors':{'B':1e-4,'C':1e-4,'Y':1e-4},'isothermal_equilibrium_calibrated':True}
  r=analyze(d);assert r['classification']=='locally positive'; assert r['H_error_upper_float']<.01
  d['B']=[[1,1],[1,1]];assert analyze(d)['state']=='UNRESOLVED'
  print(json.dumps({'synthetic_selftest':'PASS','result':r},indent=2))
 elif a.input:print(json.dumps(analyze(json.load(open(a.input))),indent=2))
 else:p.error('provide a calibrated JSON or --selftest')
