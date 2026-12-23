import numpy as np
from numpy.linalg import inv, eigvalsh

def A_K(N, nu, Om):
    V=N**3
    A=np.zeros((V,V)); K=(nu**2)*np.eye(V)
    def idx(x,y,z): return (x*N+y)*N+z
    for x in range(N):
      for y in range(N):
       for z in range(N):
        i=idx(x,y,z)
        jp=idx((x+1)%N,y,z)
        jm=idx((x-1)%N,y,z)
        A[i,jp]+=1; A[i,jm]-=1
        for dx,dy,dz in [(1,0,0),(0,1,0),(0,0,1)]:
            j=idx((x+dx)%N,(y+dy)%N,(z+dz)%N)
            K[i,i]+=Om**2; K[j,j]+=Om**2
            K[i,j]-=Om**2; K[j,i]-=Om**2
    return A,K

nu=1.3; Om=.8; T=1.7
for N in [3,4,5]:
  A,K=A_K(N,nu,Om)
  assert np.max(np.abs(A+A.T))<1e-12
  assert np.max(np.abs(K@A-A@K))<1e-11
  q=np.random.default_rng(N).standard_normal(N**3)
  p=np.random.default_rng(2*N).standard_normal(N**3)
  w,S=np.linalg.eigh(K)
  def J(q,p): return -.5*Om**2*p@(A@q)
  j0=J(q,p)
  for t in [0,.1,1,3.2,9.7]:
    wk=np.sqrt(w)
    q_t=S@((np.cos(wk*t)*(S.T@q))+(np.sin(wk*t)/wk)*(S.T@p))
    p_t=S@((np.cos(wk*t)*(S.T@p))-(wk*np.sin(wk*t))*(S.T@q))
    assert abs(J(q_t,p_t)-j0)<1e-10, (N,t)
  cov_trace=(Om**4*T**2/(4*N**3))*np.trace(A@np.linalg.solve(K,A.T))
  ks=2*np.pi*np.arange(N)/N
  KX,KY,KZ=np.meshgrid(ks,ks,ks,indexing='ij')
  drude=(Om**4*T**2/N**3)*np.sum(np.sin(KX)**2 / (nu**2+4*Om**2*(np.sin(KX/2)**2+np.sin(KY/2)**2+np.sin(KZ/2)**2)))
  assert abs(cov_trace-drude)<1e-11,(N,cov_trace,drude)
  assert drude>0
  print(f'N={N} V={N**3} D_trace={cov_trace:.12f} D_Fourier={drude:.12f} max commute error={np.max(np.abs(K@A-A@K)):.2e}')
print('PASS: exact harmonic conservation, trace-Fourier variance, positive Drude')
