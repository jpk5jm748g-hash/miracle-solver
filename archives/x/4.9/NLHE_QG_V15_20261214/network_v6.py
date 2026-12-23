"""Strong-damping site-reservoir limit, numerical cross-check only."""
from device_model_v5 import *
W=np.array([[np.sum(H[2*i:2*i+2,2*j:2*j+2]**2) if i!=j else 0 for j in range(M)] for i in range(M)])
assert set(np.unique(W))=={0.,.5,1.}
A=mu*I-H; B=np.linalg.norm(A,2); J=np.linalg.norm(H-np.kron(np.eye(M),2*sx+3*sz),2)
with open(P/'network_v6.csv','w') as f:
    wr=csv.writer(f);wr.writerow(['gamma','max_weight_error','rigorous_uniform_bound_float_display'])
    for gam in (10.,20.,40.,80.,160.,320.):
        g=2/gam; GG=np.linalg.inv(A+1j/g*I); V=np.array([[np.sum(abs(GG[2*i:2*i+2,2*j:2*j+2])**2)/g**4 if i!=j else 0 for j in range(M)] for i in range(M)])
        err=np.max(abs(V-W)); bound=2*(J+np.linalg.norm(H,2))*g*B**2
        assert err<=bound+1e-12
        wr.writerow([gam,err,bound]);print(gam,err,bound)
