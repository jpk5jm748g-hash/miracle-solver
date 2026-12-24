# Check of the all-parameter positivity of M'_{Y,N}(0+) (book p. 2400-2402) on both graphs.
import numpy as np, itertools
def graph(N, mob):
    idx=lambda i,j,k: (i%N)*N*N+(j%N)*N+(k%N)
    V=N**3; S=np.zeros((V,V)); E=set()
    for i,j,k in itertools.product(range(N),repeat=3):
        x=idx(i,j,k)
        sx = idx(0,-j if mob else j,k) if i==N-1 else idx(i+1,j,k)
        S[x,sx]=1; E.add(frozenset((x,sx)))
        E.add(frozenset((x,idx(i,j+1,k)))); E.add(frozenset((x,idx(i,j,k+1))))
    D=np.zeros((len(E),V))
    for r,e in enumerate(E):
        a,b=sorted(e); D[r,a]=1; D[r,b]=-1
    return S,D
def Mprime(N,mob,T,nu,Om):
    S,D=graph(N,mob); V=N**3; I=np.eye(V)
    K=nu**2*I+Om**2*D.T@D; C=T*np.linalg.inv(K)
    R=S-I; B=I+S.T; A=B@R; H=B.T@A@C@R.T
    vx=np.diag(R@C@R.T); ve=np.einsum('ij,jk,ik->i',D,C,D)
    AC=A@C
    s=2*np.sum(vx*np.diag(H)) - Om**2/T*sum(ve[r]*np.sum((AC@D[r])**2) for r in range(len(D)))
    return 3*T*Om**2/(4*V)*s
def bound(T,nu,Om):
    x=nu**2/Om**2; m=min(3/7,2/x)/Om**2
    d=4/(nu**2+7*Om**2)-12*Om**2*m/(nu**2+12*Om**2)
    return 3*T**3*Om**2*d/(2*(nu**2+12*Om**2))
for N in (3,4,5):
  for mob in (True,False):
    for nu in (0.01,0.3,1,2,2.1,3,10):
      mp=Mprime(N,mob,1.0,nu,1.0); b=bound(1.0,nu,1.0)
      print(N,mob,nu,round(mp,6),round(b,6),mp>=b>0)
