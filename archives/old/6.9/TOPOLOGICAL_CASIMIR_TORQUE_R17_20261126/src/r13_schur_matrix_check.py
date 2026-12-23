#!/usr/bin/env python3
"""Independent finite-dimensional Schur/derivative consistency check.

This uses a synthetic orthogonal projector in 12 dimensions. It validates
operator-algebra manipulations and differentiations, NOT a 3D Maxwell solve.
"""
import json
from pathlib import Path
import numpy as np
from numpy.linalg import inv, norm

root=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261121)
Nsite=6; dim=2; na=3; nb=3; N=(na+nb)*dim
M=rng.normal(size=(N,7)); basis,_=np.linalg.qr(M); P=basis@basis.T
wa=np.array([.28,.34,.38]);wb=np.array([.24,.35,.41]);
angles_a=[.1,.4,-.6]
ca=0.007;cb=0.005

def matrices(theta):
    u=np.array([np.cos(theta), np.sin(theta)])
    pb=np.outer(u,u)
    mats=[]; U=[]
    for j in range(na+nb):
        if j<na:
            v=np.array([np.cos(angles_a[j]),np.sin(angles_a[j])]); pi=np.outer(v,v)
            chi=ca; wt=wa[j]
        else:
            pi=pb;chi=cb; wt=wb[j-na]
        mats.append(np.sqrt(chi)*pi)
        U.append(np.sqrt(chi*wt)*pi)
    V=np.zeros((N,N));
    for i,m in enumerate(mats):
        V[dim*i:dim*(i+1),dim*i:dim*(i+1)]=m
    Uall=np.vstack(U); W=V@P@V
    return Uall,W

def q(theta,first=False):
    U,W=matrices(theta)
    Ua,Ub=U[:na*dim],U[na*dim:]
    Wa,Wb=W[:na*dim,:na*dim],W[na*dim:,na*dim:]
    if first:
        return float(-np.trace(U.T@W@U)+np.trace(Ua.T@Wa@Ua)+np.trace(Ub.T@Wb@Ub))
    S=inv(np.eye(N)+W)
    Sa=inv(np.eye(na*dim)+Wa)
    Sb=inv(np.eye(nb*dim)+Wb)
    return float(np.trace(U.T@S@U)-np.trace(Ua.T@Sa@Ua)-np.trace(Ub.T@Sb@Ub))

theta=.37; step=0.0002
qprime=(q(theta+step)-q(theta-step))/(2*step)
q1prime=(q(theta+step,True)-q(theta-step,True))/(2*step)
# Pointwise estimate uniformly controls C and C'; direct block V_A P_AB V_B.
U,W=matrices(theta)
C=W[:na*dim,na*dim:]
pAB=P[:na*dim,na*dim:]
s=np.sqrt(ca*cb)*norm(pAB,'fro')
p=np.sqrt(ca*cb*sum(wa)*sum(wb))
ss=s*s
E=2*p*s*(ca*(1+2*cb+2*ss)+3*cb+3*ss+np.sqrt(2)*(ca+cb+ss))
E+=ca*sum(wa)*ss*(2+2*cb+2*ss)
E+=cb*sum(wb)*ss*(2+4*cb+2*ss+2*np.sqrt(2))
assert abs(qprime-q1prime)<E
r=dict(scope='synthetic finite dimensional positive projector; not continuous Maxwell',
        theta=theta,chiA=ca,chiB=cb,Q_prime_numeric=qprime,
        Q_first_order_prime_numeric=q1prime,
        derivative_difference=abs(qprime-q1prime),
        rigorous_schur_bound_for_matrix=E,
        ratio=abs(qprime-q1prime)/E,check_passed=True)
(root/'results/r13_schur_matrix_check.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps(r,indent=2))
