"""Independent two-level witness, switch resolvent tests and design budgets."""
import numpy as np, math, json
from scipy.linalg import expm
from scipy.integrate import quad
from scipy.constants import physical_constants,hbar
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sx=np.array([[0.,1.],[1.,0.]]);sz=np.diag([1.,-1.]);P=np.diag([1.,0.]);I=np.eye(2)
def R(H,r,X):
    d=len(H);L=1j*(np.kron(I,H)-np.kron(H.T,I));return np.linalg.solve(r*np.eye(d*d)+L,X.reshape(-1,order='F')).reshape((d,d),order='F')
def main():
    b=.001*physical_constants['Bohr magneton'][0]*50e-6/hbar*1e-6;k=j=1.;c=.08;z=1-c;rho=(I+c*sx+z*sz)/2
    errs=[];ps=[]
    for s in (-1,1):
        H=(j*sz+s*b*sx)/2
        q=(1+(z*(k*k+j*j)+c*j*s*b)/(k*k+j*j+b*b))/2
        check=k*np.trace(P@R(H,k,rho)).real
        integ=quad(lambda t:k*np.exp(-k*t)*np.trace(P@expm(-1j*H*t)@rho@expm(1j*H*t)).real,0,40,epsabs=1e-12)[0]
        errs.extend([abs(q-check),abs(q-integ)]);ps.append(q)
    # R0(r+lambda) + lambda R0(r) R0(r+lambda) = R0(r)
    H=(j*sz+b*sx)/2;X=rho-I/2;res=[]
    for r in (1,1.2,2):
        for lam in (.1,1,10):
            Y=R(H,r+lam,X);res.append(float(np.max(abs(Y+lam*R(H,r,Y)-R(H,r,X)))))
    c2=.0336;alpha=.05;ang=math.radians(5);e=math.sin(ang)/(1+math.sin(ang));N=math.ceil(225*math.log(12/alpha)/(2*c2*c2*e*e))
    # verification of optimal j value analytically: (j-sqrt(k^2+b^2))^2>=0
    out=dict(polar_b_rad_us=b,initial_min_eigenvalue=float(np.linalg.eigvalsh(rho)[0]),polar_yields=ps,polar_signed_contrast=ps[1]-ps[0],optimal_j=math.sqrt(k*k+b*b),optimal_contrast=c*abs(b)/(2*math.sqrt(k*k+b*b)),polar_crosscheck=max(errs),identical_switch_residual=max(res),quadrupole_budget_5deg_95=N,quadrupole_allowed_operator_error=e,uniformization_m_1e4=math.ceil(math.log(1e-4)/math.log(.5)),uniformization_m_1e6=math.ceil(math.log(1e-6)/math.log(.5)))
    assert max(errs)<1e-11 and max(res)<1e-12 and out['initial_min_eigenvalue']>0
    (ROOT/'r4_theory_checks.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
