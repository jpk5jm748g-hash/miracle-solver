"""Run on the existing Deepnote shared machine to propose recovery SDP candidates.
The returned numerical results are not certificates. Run r04_sdp_exact_certificate.py on the saved data separately.
This is the SLSQP block used in the successful external execution.
"""
def nmq_r04_sdp_scipy():
 import numpy as np, json
 from scipy.optimize import minimize
 K0=[np.diag([1.,.8]),np.array([[0.,.6],[0.,0.]])]
 O=np.array([[.6,-.8],[.8,.6]])
 K1=[O@np.diag([1.,.6]),O@np.array([[0.,.8],[0.,0.]])]
 C=np.array([sum(np.outer(k.ravel(),k.ravel()) for k in K)/4 for K in [K0,K1]])
 ix=np.triu_indices(4)
 def J(x):
  a=np.zeros((4,4));a[ix]=x[:10];return a+a.T-np.diag(a.diagonal())
 def tp(x):
  a=J(x);return np.array([a[0,0]+a[1,1]-1,a[2,2]+a[3,3]-1,a[0,2]+a[1,3]])
 def pos(x): return np.r_[np.linalg.eigvalsh(J(x)),np.einsum('kij,ji->k',C,J(x))-x[-1]]
 p=minimize(lambda x:-x[-1],np.r_[(np.eye(4)/2)[ix],0.],method='SLSQP',constraints=[{'type':'eq','fun':tp},{'type':'ineq','fun':pos}],options={'ftol':1e-12,'maxiter':1500})
 def Y(x):return np.array([[x[0],x[1]],[x[1],x[2]]])
 def slack(x):return np.linalg.eigvalsh(np.kron(Y(x),np.eye(2))-x[3]*C[0]-(1-x[3])*C[1])
 d=minimize(lambda x:x[0]+x[2],[1.,0,1.,.5],method='SLSQP',bounds=[(None,None)]*3+[(0,1)],constraints=[{'type':'ineq','fun':slack}],options={'ftol':1e-12,'maxiter':1500})
 print(json.dumps({'solver':'SciPy SLSQP eigenvalue constraints','primal_success':bool(p.success),'dual_success':bool(d.success),'primal_message':str(p.message),'dual_message':str(d.message),'primal':float(p.x[-1]),'dual':float(d.fun),'J':J(p.x).tolist(),'Y':Y(d.x).tolist(),'lambda':float(d.x[3]),'primal_residual':pos(p.x).tolist(),'dual_slack':slack(d.x).tolist()}))
if __name__=='__main__':nmq_r04_sdp_scipy()
