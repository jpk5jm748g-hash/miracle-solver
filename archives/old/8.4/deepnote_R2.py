import numpy as np, json
from scipy.linalg import expm
# R2: normalized reference benchmarks, not a fabricated semiconductor device.
def slab(n, phase):
    c,s=np.cos(phase),np.sin(phase)
    return np.array([[c,1j*s/n],[1j*n*s,c]],complex)
def rt(layers, f):
    P=np.eye(2,dtype=complex)
    for n,d in layers: P=slab(n,2*np.pi*f*n*d)@P
    a=np.array([1,1]); b=np.array([1,-1])
    r,t=np.linalg.solve(np.column_stack([P@b,-a]),-P@a)
    return abs(r)**2,abs(t)**2
lo,hi,N=1.45,2.,4
layers=[(lo,1/(4*lo)),(hi,1/(4*hi))]*N
R,T=rt(layers,1.)
T_exact=4/((hi/lo)**N+(lo/hi)**N)**2
balance=max(abs(sum(rt(layers,f))-1) for f in np.linspace(.8,1.2,81))
assert abs(T-T_exact)<1e-12 and balance<1e-12
# open three-port finite QWZ reference, dimensionless wide-band scattering
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1.,-1.])
nx,ny=6,5; d=2*nx*ny
H=np.kron(np.eye(nx*ny),-sz).astype(complex)
def ix(x,y): return 2*(x*ny+y)
for x in range(nx):
    for y in range(ny):
        i=ix(x,y)
        for dx,dy,B in [(1,0,(sz-1j*sx)/2),(0,1,(sz-1j*sy)/2)]:
            if x+dx<nx and y+dy<ny:
                j=ix(x+dx,y+dy); H[i:i+2,j:j+2]=B; H[j:j+2,i:i+2]=B.conj().T
W=np.zeros((d,3),complex)
for k,(x,y) in enumerate([(0,0),(5,0),(5,4)]): W[ix(x,y):ix(x,y)+2,k]=[.5,.5]
Gamma=.05*np.eye(d); A=.13*np.eye(d)-H+1j*(W@W.conj().T+Gamma)/2
X=np.linalg.solve(A,W); S=np.eye(3)-1j*W.conj().T@X
err=np.linalg.norm(np.eye(3)-S.conj().T@S-X.conj().T@Gamma@X,2)
beta=np.linalg.svd(A,compute_uv=False)[-1]; delta=.002
V=delta*np.diag(np.cos(np.arange(d))); Sp=np.eye(3)-1j*W.conj().T@np.linalg.solve(A-V,W)
bound=np.linalg.norm(W,2)**2*delta/(beta*(beta-delta))
actual=np.linalg.norm(Sp-S,2)
assert err<1e-11 and actual<=bound+1e-12
# rotating two-polarization Jones generator; endpoint sign is included
rows=[]
for bL in [5.,20.,100.]:
    exact=-expm(-1j*(bL*sz-np.pi*sy))
    U=np.eye(2,dtype=complex); steps=4096
    for j in range(steps):
        s=(j+.5)/steps
        G=bL*(np.cos(2*np.pi*s)*sz+np.sin(2*np.pi*s)*sx)
        U=expm(-1j*G/steps)@U
    e=np.linalg.norm(U-exact,2)
    p=abs(exact[1,0])**2; cap=np.pi**2/(bL**2+np.pi**2)
    assert p<=cap+1e-12 and e<1e-3
    rows.append(dict(bL=bL,transition=float(p),cap=float(cap),midpoint_error=float(e)))
# erasure recursion for independent shares
q=.1; levels=[q]
for _ in range(4):
    q=q*q*(3-2*q); levels.append(q)
print(json.dumps(dict(scope="reference models only; floating-point",maxwell=dict(R=R,T=T,exact_T=T_exact,max_energy_balance_error=balance),qwz=dict(beta=float(beta),passivity_identity_error=float(err),actual_change=float(actual),upper_bound=float(bound),min_singular_value=float(np.linalg.svd(S,compute_uv=False)[-1])),holonomy=rows,erasure_levels=levels),indent=2))