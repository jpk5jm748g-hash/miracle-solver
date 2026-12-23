"""Floating FHS diagnostics only, not a rigorous Chern certificate."""
from certify_R22_flux_surface import *
from ed_fci import fock_hamiltonian
X=np.array([sum((j//2)%3 for j in range(18) if s>>j&1) for s in st]);Y=np.array([sum(j//6 for j in range(18) if s>>j&1) for s in st])
def frame(x,y):
 a=np.array([1,np.cos(x/3),-np.sin(x/3),np.cos(y/3),-np.sin(y/3)])
 candidates=[]
 for b,(kx,ky,ar,ai,err) in enumerate(blocks):
  h=np.tensordot(a,ar+1j*ai,axes=1)/S
  e,v=eigh(h,subset_by_index=(0,6),driver='evr',check_finite=False)
  for j in range(7):candidates.append((e[j],b,v[:,j]))
 candidates.sort(key=lambda a:a[0]);v=np.column_stack([bases[b]@vv for e,b,vv in candidates[:6]])
 v=np.exp(1j*(x*X+y*Y)/3)[:,None]*v
 v=np.linalg.qr(v)[0];return v,float(candidates[6][0]-candidates[5][0])
def run(n):
 data={};g=[]
 for i,j in it.product(range(n),repeat=2):
  v,d=frame(2*np.pi*i/n,2*np.pi*j/n);data[i,j]=v;g.append(d)
 links={};min_s=1.
 for i,j in data:
  for k,(u,v) in enumerate(((i+1,j),(i,j+1))):
   z=data[i,j].conj().T@data[u%n,v%n];min_s=min(min_s,float(np.linalg.svd(z,compute_uv=False)[-1]));det=np.linalg.det(z);links[i,j,k]=det/abs(det)
 ph=[np.angle(links[i,j,0]*links[(i+1)%n,j,1]*links[i,(j+1)%n,0].conjugate()*links[i,j,1].conjugate()) for i,j in data]
 return {'mesh':n,'FHS_with_iTr_sign':float(-sum(ph)/(2*np.pi)),'min_gap_diagnostic':min(g),'min_overlap_singular_value':min_s,'max_abs_plaquette_phase':max(map(abs,ph))}
if __name__=='__main__':
 results=[run(n) for n in (9,15,21)];print(results);(ROOT/'results/R22_chern_diagnostic.json').write_text(json.dumps({'scope':'floating FHS diagnostic, NOT exact integer certification','results':results},indent=2)+'\n')
