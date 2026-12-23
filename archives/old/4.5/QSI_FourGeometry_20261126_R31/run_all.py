#!/usr/bin/env python3
"""Reproduce QSI ring-only L=2 integer graph and exact dynamical moments.
Run from this directory: python run_all.py
No experimental input; eigenvalues are in units of g, moments use hbar=mu=1.
"""
import os, pathlib, collections, json, csv, time
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
import scipy.linalg as la
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from qsi_core import Diamond, PRIM

OUT=pathlib.Path(__file__).resolve().parent
FIG=OUT/'figures'; DAT=OUT/'data'
FIG.mkdir(exist_ok=True); DAT.mkdir(exist_ok=True)
plt.rcParams.update({'figure.dpi':125,'savefig.dpi':180,'font.size':10,'axes.titlesize':11,'axes.labelsize':10,'legend.fontsize':9})

def savefig(fname):
 plt.tight_layout();plt.savefig(FIG/fname,bbox_inches='tight');plt.close()

def geom_figure(d):
 fig,ax=plt.subplots(figsize=(6.1,3.15));cycle,_=d.contractible_hexagons()[0]
 th=np.arange(6)*np.pi/3+np.pi/6
 xy=np.stack([np.cos(th),np.sin(th)],axis=1)
 for i in range(6):
  p=xy[i];r=xy[(i+1)%6]
  ax.plot([p[0],r[0]],[p[1],r[1]],color='#555e72',linewidth=2.5,zorder=1)
  mid=(p+r)/2
  ax.scatter([mid[0]],[mid[1]],s=190,c=('#3061a9' if i%2==0 else '#db8051'),zorder=3)
  ax.text(mid[0],mid[1],('+' if i%2==0 else '-'),color='white',ha='center',va='center',weight='bold',zorder=4)
 ax.scatter(xy[:,0],xy[:,1],s=56,color='#4c4c4c',zorder=5)
 ax.text(0,-1.25,'Alternating spin-1/2 links on an elementary diamond hexagon',ha='center',fontsize=9)
 ax.text(0,0,'$W_h+W_h^\\dagger$',ha='center',va='center',fontsize=14)
 ax.set_aspect('equal');ax.axis('off');ax.set_xlim(-1.33,1.33);ax.set_ylim(-1.55,1.16)
 savefig('local_hexagon.png')

def q_from_h(h,L):
 # Reciprocal primitive supercell wavevector: q*L*a_i=2pi h_i.
 return (2*np.pi/L)*np.linalg.solve(PRIM.T,np.array(h,dtype=float))

def moments_for_q(d,states_comp,components,ground,ev,vec,h):
 n=len(states_comp);q=q_from_h(h,d.L);hat=q/np.linalg.norm(q)
 pol=np.eye(3)-np.outer(hat,hat)
 spin=np.array([[.5 if (s>>i)&1 else -.5 for i in range(len(d.edges))] for s in states_comp])
 fac=(np.exp(-1j*d.rxyz@q)[:,None]*d.axes)/np.sqrt(len(d.edges))
 m=spin@fac # states x Cartesian
 # The uniform positive PF ground vector is exactly |0>=ones/sqrt(n).
 comp_ground=np.ones(n)/np.sqrt(n)
 # Only connected 384 block is used. eigensystem is real, all phases unrestricted.
 overlap=(vec.T@m)/np.sqrt(n) # eigenmode x Cartesian
 weights=np.real(np.einsum('na,ab,nb->n',np.conjugate(overlap),pol,overlap))
 weights=np.clip(weights,0,None)
 energy=8-ev
 s0=np.real(np.mean(np.einsum('na,ab,nb->n',m.conj(),pol,m)))
 meanm=np.mean(m,axis=0)
 elastic=float(np.real(meanm.conj()@pol@meanm))
 # First moment exact graph Dirichlet form; every undirected edge once.
 s1_dir=0.;lap=np.zeros_like(m)
 for i,vs in enumerate(components):
  lap[i]=8*m[i]-np.sum(m[vs],axis=0)
  for j in vs:
   if i<j:
    u=m[i]-m[j];s1_dir += np.real(u.conj()@pol@u)
 s1_dir/=n
 s2_dir=float(np.real(np.mean(np.einsum('na,ab,nb->n',lap.conj(),pol,lap))))
 s1_spec=float(energy@weights)
 s2_spec=float((energy**2)@weights)
 s0_spec=float(np.sum(weights))
 assert np.all(energy>=-1e-9)
 assert abs(s0-s0_spec)<3e-12,(h,'0',s0,s0_spec)
 assert abs(s1_dir-s1_spec)<3e-11,(h,'1',s1_dir,s1_spec)
 assert abs(s2_dir-s2_spec)<3e-10,(h,'2',s2_dir,s2_spec)
 assert abs(weights[0]-elastic)<5e-12,(h,weights[0],elastic)
 return {'h':list(h),'q_cartesian':q.tolist(),'m0':float(s0),'elastic':elastic,'inelastic_m0':float(s0-elastic), 'm1':float(s1_dir),'m2':float(s2_dir), 'errors': [abs(s0-s0_spec),abs(s1_dir-s1_spec),abs(s2_dir-s2_spec)]},energy,weights

def main():
 t0=time.time();d=Diamond(2);hx=d.contractible_hexagons();all6=d.cycles(6);states=d.ice_enumerate()
 assert len(all6)==128 and len(hx)==32 and len(states)==2970
 graph=d.ring_graph(states); row=[i for i,nb in enumerate(graph) for j in nb];col=[j for i,nb in enumerate(graph) for j in nb]
 adj=csr_matrix((np.ones(len(row),dtype=np.int8),(row,col)),shape=(len(states),)*2)
 assert (adj-adj.T).nnz==0
 num,cc=connected_components(adj,directed=False)
 sizes=collections.Counter(cc);hist=collections.Counter(sizes.values()); assert num==493 and hist=={384:1,140:12,72:6,1:474},hist
 cmax=max(sizes,key=sizes.get);ids=np.where(cc==cmax)[0];assert len(ids)==384
 inds={int(gid):k for k,gid in enumerate(ids)}
 subnb=[[inds[j] for j in graph[int(i)]] for i in ids]
 assert all(len(nb)==8 for nb in subnb)
 # Exact integer degree argument plus full reachability: unique E0=-8g.
 sg=adj[ids][:,ids].toarray().astype(float)
 eig,vec=la.eigh(sg,check_finite=True)
 order=np.argsort(eig)[::-1]
 eig=eig[order];vec=vec[:,order]
 # Fix leading eigenvector to nonnegative, explicitly confirm uniform PF vector.
 assert abs(eig[0]-8)<1e-12
 assert np.linalg.norm(sg@np.ones(384)-8*np.ones(384))<1e-12
 if np.mean(vec[:,0])<0:vec[:,0]*=-1
 assert np.linalg.norm(vec[:,0]-np.ones(384)/np.sqrt(384))<2e-12
 # BFS exact diameter
 from collections import deque
 diameter=0
 for i in range(384):
  dist={i:0}; queue=deque([i])
  while queue:
   v=queue.popleft()
   for j in subnb[v]:
    if j not in dist:dist[j]=dist[v]+1;queue.append(j)
  assert len(dist)==384
  diameter=max(diameter,max(dist.values()))
 assert diameter==8
 # entire graph largest eigenvalues for spectral gap (independent sparse eigensolver)
 evall=eigsh(adj.astype(float),k=10,which='LA',return_eigenvectors=False,tol=1e-12,maxiter=10000)
 evall=np.sort(evall)[::-1]
 gap=float(evall[0]-evall[1]);assert abs(gap-1.732718245036)<1e-8,gap
 degree_hist=collections.Counter(map(len,graph))
 sector_hist=collections.Counter(map(d.flux,states));assert sector_hist[(0,0,0)]==396
 assert all(d.flux(states[i])==d.flux(states[j]) for i,nb in enumerate(graph) for j in nb)
 vals0=np.linalg.eigvalsh(adj[[i for i,s in enumerate(states) if d.flux(s)==(0,0,0)]][:,[i for i,s in enumerate(states) if d.flux(s)==(0,0,0)]].toarray().astype(float))
 zero_gap=8-float(vals0[-2]);assert abs(zero_gap-2)<1e-10
 # Data artifacts
 with open(DAT/'ice_states_L2_hex.txt','w') as f:
  f.write('# 2970 exact ice configurations, 32-bit hexadecimal: bit e is S^z_e=+1/2\n')
  for s in states:f.write(f'{s:08x}\n')
 from scipy.sparse import save_npz
 save_npz(DAT/'ring_adjacency_L2.npz',adj)
 with open(DAT/'spectrum_384_component.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow(['level','adjacency_eigenvalue','energy_over_g','excitation_over_g'])
  for i,val in enumerate(eig):w.writerow([i,format(val,'.16g'),format(-val,'.16g'),format(8-val,'.16g')])
 with open(DAT/'spectrum_zero_flux_396.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow(['level','energy_over_g','excitation_over_g'])
  for i,val in enumerate(vals0[::-1]):w.writerow([i,format(-val,'.16g'),format(8-val,'.16g')])
 hs=[(1,0,0),(1,1,0),(1,1,1),(2,0,0),(0,1,1),(2,1,0),(2,2,0)]
 moments=[]; lines={}
 for h in hs:
  m,e,w=moments_for_q(d,[states[i] for i in ids],subnb,np.ones(384)/np.sqrt(384),eig,vec,h)
  moments.append(m);lines['_'.join(map(str,h))]=(e,w)
  with open(DAT/f'dynamical_h{h[0]}{h[1]}{h[2]}.csv','w',newline='') as f:
   wr=csv.writer(f);wr.writerow(['excitation_over_g','neutron_transverse_weight_per_spin'])
   wr.writerows((format(float(a),'.16g'),format(float(b),'.16g')) for a,b in zip(e,w))
 with open(DAT/'exact_moments.csv','w',newline='') as f:
  wr=csv.writer(f);wr.writerow(['h','m0','elastic','inelastic_m0','m1_over_g','m2_over_g2','max_spectral_sum_error'])
  for m in moments:wr.writerow([''.join(map(str,m['h'])),*([format(m[k],'.16g') for k in ['m0','elastic','inelastic_m0','m1','m2']]),format(max(m['errors']),'.5g')])
 res={'conventions':{'L':2,'Ns':32,'Nt':16,'g_unit':1,'hbar_unit':1,'moment_unit':1,'twice_flux_seam_cut':'sum of 2*S^z on alpha=j+1 links at r_j=0'},
  'graph':{'ice_states':len(states),'all_6_cycles':len(all6),'contractible_hexagons':len(hx),'total_graph_edges':int(adj.nnz//2),'components':num,'component_sizes':dict(sorted((str(k),v) for k,v in hist.items())),'vertex_degrees':dict(sorted((str(k),v) for k,v in degree_hist.items())),'largest_regular_component':384,'largest_component_diameter':diameter,'zero_flux_states':sector_hist[(0,0,0)],'max_adjacency_eigenvalue_exact':8,'global_gap_over_g_numeric':gap,'zero_flux_gap_over_g_numeric':zero_gap, 'certified_gap_lower_over_g':min(4/(384*diameter),1/(140*140))},
  'dynamic_moments':moments,'eigen_residual_max':float(np.max(np.linalg.norm(sg@vec-vec*eig,axis=0))),'generated_UTC':'N/A: deterministic local execution'}
 with open(DAT/'certification.json','w') as f:json.dump(res,f,indent=2)
 # figs
 geom_figure(d)
 fig,ax=plt.subplots(figsize=(6.3,3.1))
 energies=8-eig[:90]; ax.vlines(np.arange(90),0,energies,color='#315a89',linewidth=1.1)
 ax.set(xlabel='Excitation index within connected 384-state block',ylabel=r'$(E_n-E_0)/g$',title='Finite L=2 ring-only spectrum: exact $E_0=-8g$')
 ax.grid(alpha=.2);savefig('finite_spectrum.png')
 fig,ax=plt.subplots(figsize=(6.3,3.1))
 egrid=np.linspace(0,12,650);sigma=.12
 for h,clr in zip(hs[:2],['#3164a4','#ce7747']):
  e,w=lines['_'.join(map(str,h))]
  broad=np.sum(w[:,None]*np.exp(-.5*((egrid[None,:]-e[:,None])/sigma)**2)/(np.sqrt(2*np.pi)*sigma),axis=0)
  ax.plot(egrid,broad,label=rf'$h={h}$',linewidth=1.7,color=clr)
 ax.set(xlabel=r'$(E-E_0)/g$',ylabel=r'Broadened $S_\perp(h,\omega)$ (arb. units)',title=r'Exact finite-ring dynamic structure factor, $\sigma=0.12g$')
 ax.legend();ax.grid(alpha=.15);savefig('dynamical_S_L2.png')
 fig,ax=plt.subplots(figsize=(6.3,3.1))
 x=np.arange(len(moments))
 ax.bar(x-.28,[m['inelastic_m0'] for m in moments],width=.28,label='Inelastic $m_0$')
 ax.bar(x,[m['m1'] for m in moments],width=.28,label=r'First moment $m_1/g$')
 ax.bar(x+.28,[m['m2'] for m in moments],width=.28,label=r'Second moment $m_2/g^2$')
 ax.set_xticks(x,[''.join(map(str,h)) for h in hs]);ax.set(xlabel='Supercell reciprocal index $h$',ylabel='Normalized exact moment',title='No diagonalization needed for the three moments')
 ax.legend(fontsize=8,ncol=3);ax.grid(axis='y',alpha=.18);savefig('exact_moments.png')
 fig,ax=plt.subplots(figsize=(6.3,3.1))
 kx=np.r_[np.linspace(0,np.pi,110),np.pi*np.ones(110),np.pi*np.ones(110)]
 ky=np.r_[np.zeros(110),np.linspace(0,np.pi,110),np.pi*np.ones(110)]
 kz=np.r_[np.zeros(110),np.zeros(110),np.linspace(0,np.pi,110)]
 freq=2*np.sqrt(np.sin(kx/2)**2+np.sin(ky/2)**2+np.sin(kz/2)**2)
 ax.plot(np.arange(len(freq)),freq,color='#315a89',linewidth=2,label='Each of two transverse branches')
 for x in [109,219]:ax.axvline(x,alpha=.3,color='gray',lw=.8)
 ax.set_xticks([0,109,219,329],[r'$\Gamma$',r'$X$',r'$M$',r'$R$'])
 ax.set(xlabel=r'Cubic-lattice momentum path, $a=1$',ylabel=r'$\omega/\sqrt{UK}$',title='Independent harmonic Maxwell-rotor comparison')
 ax.legend(loc='upper left');ax.grid(alpha=.15);savefig('harmonic_maxwell.png')
 print(json.dumps(res,indent=2))
 print('DONE runtime',round(time.time()-t0,2),'s')
if __name__=='__main__':main()
