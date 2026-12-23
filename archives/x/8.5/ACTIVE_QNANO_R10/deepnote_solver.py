"""Independent floating-point solver notebook (registered in Deepnote, execution quota blocked).
The Maxwell initial state here has norm one, sqrt(2) times D=cos(x) in the exact rational certificate.
Run in Deepnote, not part of the executed R2 exact rational checks.
"""
import numpy as np
from scipy.linalg import expm, eigh
from scipy.integrate import quad
import json
# finite nondegenerate pump ladder, exact basis conversion, support n=1,...,N
pump=[]
for N in [1,2,4,8,16,32,64,128]:
    A=(np.eye(N,k=1)+np.eye(N,k=-1))/2
    c=np.sin(np.pi*np.arange(1,N+1)/(N+1))*np.sqrt(2/(N+1))
    z=float(c@A@c)
    opt=float(eigh(A,eigvals_only=True)[-1])
    theory=float(np.cos(np.pi/(N+1)))
    assert abs(opt-theory)<1e-12 and abs(z-theory)<1e-12
    pump.append(dict(N=N,coherence=z,diamond_half=(1-z)/2,eig_residual=abs(opt-theory)))
# Periodic Maxwell in dimensionless x,t; D_y, B_z, epsilon^-1=1+d cos(x).
d=.2; T=.25
def system(N):
    k=np.arange(-N,N+1); m=len(k)
    a=np.eye(m)+d/2*(np.eye(m,k=1)+np.eye(m,k=-1))
    J=-1j*np.diag(k)
    A=np.block([[np.zeros((m,m)),J],[J@a,np.zeros((m,m))]])
    W=np.block([[a,np.zeros((m,m))],[np.zeros((m,m)),np.eye(m)]])
    x=np.zeros(2*m,complex); x[N+1]=1/np.sqrt(2); x[N-1]=1/np.sqrt(2)
    return A,W,x
maxwell=[]
Ar,Wr,xr=system(16)
ref=expm(T*Ar)@xr
for N in [1,2,3,4,6,8]:
    A,W,x=system(N); m=2*N+1
    def state(t): return expm(t*A)@x
    def residual(t):
        z=state(t)
        return (N+1)*d/2*np.linalg.norm(z[[0,m-1]])
    z=state(T)
    residual_integral=quad(residual,0,T,epsabs=1e-13)[0]
    zlift=np.zeros_like(ref); zlift[16-N:17+N]=z[:m]; zlift[33+16-N:33+17+N]=z[m:]
    e=ref-zlift
    err=np.sqrt(max(0,np.real(e.conj()@Wr@e)))
    skew=np.linalg.norm(A.conj().T@W+W@A)
    edrift=abs(np.real(z.conj()@W@z-x.conj()@W@x))
    assert err<=residual_integral+2e-12 and skew<1e-12 and edrift<1e-12
    maxwell.append(dict(N=N,finite_reference_error=float(err),residual_integral=residual_integral,energy_drift=float(edrift),skew_residual=float(skew)))
# Conditional displacement closed-loop CZ: branch phase from Weyl multiplication.
a=np.sqrt(np.pi/2); b=1j*a
gate=[]
for p,q in [(0,0),(0,1),(1,0),(1,1)]:
    phase=0.; z=0j
    for w in [p*a,q*b,-p*a,-q*b]:
        phase+=np.imag(w*np.conj(z)); z+=w
    gate.append(dict(p=p,q=q,phase=float(phase),closure=float(abs(z)),target_error=float(abs(np.exp(1j*phase)-(-1)**(p*q)))))
assert max(row['target_error'] for row in gate)<1e-12
print(json.dumps(dict(pump=pump,maxwell=maxwell,gate=gate,qualification="floating-point cross-checks; not interval certificates or device measurements"),indent=2))
