import numpy as np, json
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
# Count resolved optical drive, three levels g,e,s. Excited state e emits desired photon,
# s is an off-resonant transition with an unobserved decay. After pulse no pump.
rng=np.random.default_rng(27)
L=np.zeros((3,3),complex); L[0,1]=1
Ls=np.zeros((3,3),complex); Ls[0,2]=1
def pulse(tp,delta,leak,gamma=1.,gs=.7):
    om=np.pi/tp
    H=np.array([[0,om/2,leak*om/2],[om/2,0,0],[leak*om/2,0,delta]],complex)
    J=np.sqrt(gamma)*L; K=np.sqrt(gs)*Ls
    JJ=J.conj().T@J; KK=K.conj().T@K
    def rhs(t,y):
        r=y.reshape(3,3,3); z=np.empty_like(r)
        for j in range(3):
            a=r[j]
            z[j]=-1j*(H@a-a@H)-.5*(JJ@a+a@JJ)+K@a@K.conj().T-.5*(KK@a+a@KK)
            if j>0: z[j]+=J@r[j-1]@J.conj().T
            if j==2: z[j]+=J@a@J.conj().T
        return z.ravel()
    r=np.zeros((3,3,3),complex);r[0,0,0]=1
    y=solve_ivp(rhs,(0,tp),r.ravel(),rtol=1e-10,atol=1e-12,method="DOP853").y[:,-1].reshape(3,3,3)
    # exact final count after waiting for e and s to decay (s yields no target photon)
    p0=(y[0,0,0]+y[0,2,2]).real
    p1=(y[0,1,1]+y[1,0,0]+y[1,2,2]).real
    p2=(np.trace(y[2])+y[1,1,1]).real
    assert abs(p0+p1+p2-1)<1e-9 and p2<=gamma*tp+1e-9
    return [p0,p1,p2]
for tp in [.025,.1,.4]:
    p=pulse(tp,delta=60,leak=.1)
    print(json.dumps({'stage':'finite_drive','duration':tp,'p0':p[0],'p1':p[1],'p_ge2':p[2],'multiphoton_upper':tp,'probability_ledger_error':abs(sum(p)-1)}))
# Real T^3 lattice Hamiltonian, synthetic nearest-neighbor defect; not DFT.
n=5; shape=(n,n,n); M=n**3
H=np.zeros((M,M))
for p in range(M):
    idx=list(np.unravel_index(p,shape))
    for axis in range(3):
        j=idx.copy();j[axis]=(j[axis]+1)%n
        q=np.ravel_multi_index(j,shape);H[p,q]=H[q,p]=-1
H[0,0]=-9
w,v=eigh(H)
E=w[0]; psi=v[:,0]; gap=w[1]-E
Q=H[1:,1:]; qval=eigh(Q,eigvals_only=True)
d=min(abs(qval-E)); V=H[1:,0]
ratio=np.linalg.norm(psi[1:])/abs(psi[0]); upper=np.linalg.norm(V)/d
assert ratio<=upper+1e-12
print(json.dumps({'stage':'T3_defect','sites':M,'eigenvalue':E,'gap':gap,'residual':float(np.linalg.norm(H@psi-E*psi)),'projection_ratio':ratio,'projection_bound':upper,'Q_resolvent_gap':d}))
