import numpy as np
from scipy.linalg import expm
J=np.array([[0.,-1.],[1.,0.]])
O=np.zeros((2,2)); K=np.kron(np.eye(2),J)
eps=np.diag([2.25,4.]); w=2*np.pi; L=3.; k=np.pi/L
M=np.block([[O,-1j*w*J],[1j*w*J@eps,O]])
exact=-expm((M-k*K)*L)
P=np.eye(4,dtype=complex)
for j in range(4096):
    s=L*(j+.5)/4096
    Q=expm(k*s*K)
    P=expm(Q@M@Q.T*L/4096)@P
# Flux form, proportional to real E cross H*
G=np.block([[O,-J],[J,O]])
err=np.linalg.norm(exact.conj().T@G@exact-G,2)
diff=np.linalg.norm(P-exact,2)
assert err<1e-9 and diff<1e-3
print({"vector_maxwell_flux_residual":float(err),"midpoint_error":float(diff)})