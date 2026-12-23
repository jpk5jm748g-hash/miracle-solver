#!/usr/bin/env python3
"""Three internal H3+ shape coordinates; local symmetrized finite ECG BO Hessian."""
from polyatomic import *
from scipy.linalg import eigh
from itertools import permutations
from scipy.optimize import minimize_scalar
def xyz(q):
 a,b,c=q;x=(a*a+b*b-c*c)/(2*a);y=np.sqrt(b*b-x*x);return np.array([[0,0,0],[a,0,0],[x,y,0]])
def main():
 p=np.loadtxt(D/'h3_path_basis.csv',delimiter=',')
 perms=list(permutations(range(3)))
 def raw(q):return energy(p,xyz(q))[0]
 def fn(q):return np.mean([raw(np.array(x)) for x in sorted(set(tuple(np.array(q)[list(y)]) for y in perms))])
 opt=minimize_scalar(lambda r:raw(np.full(3,r)),bounds=(1.58,1.72),method='bounded',options={'xatol':1e-8});q=np.full(3,opt.x);e0=fn(q)
 results=[]
 for h in [.02,.01,.005]:
  diag=(fn(q+np.array([h,0,0]))+fn(q-np.array([h,0,0]))-2*e0)/h**2
  off=(fn(q+np.array([h,h,0]))-2*fn(q+np.array([h,-h,0]))+fn(q-np.array([h,h,0])))/(4*h*h)
  H=np.full((3,3),off);np.fill_diagonal(H,diag)
  mass=1836.15267343;G=(1.5*np.eye(3)+.5*np.ones((3,3)))/mass;ge,gu=eigh(G);Groot=(gu*np.sqrt(ge))@gu.T;w2=eigh(Groot@H@Groot,eigvals_only=True);freq=np.sqrt(w2)*219474.6313632
  result=dict(step_bohr=h,diagonal_Eh_per_bohr2=diag,offdiagonal_Eh_per_bohr2=off,hessian_eigenvalues_Eh_per_bohr2=eigh(H,eigvals_only=True).tolist(),harmonic_wavenumbers_cm_inverse=freq.tolist());results.append(result);print(result,flush=True)
 asym=[raw(q+np.array([.04,0,0])),raw(q+np.array([0,.04,0])),raw(q+np.array([0,0,.04]))]
 out=dict(equal_side_bohr=opt.x,energy_Eh=opt.fun,rank=energy(p,xyz(q))[1],basis_label_spread_Eh=max(asym)-min(asym),refinement=results,scope='Permutation-averaged finite ECG BO surface; local harmonic analysis, no full dynamics or global capture.');(D/'v4_h3_geometry.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
if __name__=='__main__':main()
