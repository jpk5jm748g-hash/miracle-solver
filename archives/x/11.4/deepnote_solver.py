import numpy as np, json
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import eigs
# EP2 passive model, frequencies dimensionless
H=np.array([[-3j,1],[1,-1j]],complex)
J=H+2j*np.eye(2)
out={"nilpotent_residual":float(np.linalg.norm(J@J)), "rank":int(np.linalg.matrix_rank(J))}
# exact ring round-trip matrix; TEM propagation with reflectionless junction
a,b=.12,.04
d1,d2=np.exp(-np.array([a,b]))
c=2*np.sqrt(d1*d2)/(d1+d2)
s=np.sqrt(1-c*c)
M=np.diag([d1,d2])@np.array([[c,-1j*s],[-1j*s,c]])
m=np.sqrt(d1*d2)
out["ring"]={"c":float(c),"coupler_power":float(s*s),"eigenvalue":float(m),"nilpotent_residual":float(np.linalg.norm((M-m*np.eye(2))@(M-m*np.eye(2))))}
# 1D TEM Maxwell forward characteristic upwind, time normalized by round trip
grid=[]
for n in [16,32,64,128]:
    # actual sparse finite-difference operator at a slightly detuned point
    Md=M@np.diag([np.exp(0.002j),1])
    A=lil_matrix((2*n,2*n),dtype=complex)
    for k in range(n):
        A[2*k:2*k+2,2*k:2*k+2]=-n*np.eye(2)
        if k: A[2*k:2*k+2,2*k-2:2*k]=n*np.eye(2)
        else: A[:2,-2:]=n*Md
    vals=eigs(A.tocsc(),k=2,sigma=-.08,return_eigenvectors=False)
    roots=np.log(np.linalg.eigvals(Md))
    err=min(max(abs(vals-roots)),max(abs(vals-roots[::-1])))
    grid.append([n,float(err)])
out["maxwell_grid"]=grid
# passive, EP encircling: use scaled state exp(+2t) to avoid underflow
def h(t,T,d):
    phi=d*2*np.pi*t/T
    delta=.4*np.cos(phi); g=1+.4*np.sin(phi)
    return np.array([[delta-1j,g],[g,-delta+1j]],complex)
_,V=np.linalg.eig(h(0,1,1))
V=V/np.linalg.norm(V,axis=0)
rows=[]
for T in [2,8,20]:
    for direction in [-1,1]:
        for k in range(2):
            v=V[:,k]
            q=solve_ivp(lambda t,y:-1j*h(t,T,direction)@y,[0,T],v,rtol=1e-10,atol=1e-12).y[:,-1]
            p=np.vdot(q,q).real*np.exp(-4*T)
            F=abs(np.vdot(V[:,1-k],q))**2/np.vdot(q,q).real
            rows.append([T,direction,k,float(F),float(p),float(F*p)])
out["switch"]=rows
print(json.dumps(out,indent=2))
