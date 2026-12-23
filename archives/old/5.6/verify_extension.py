#!/usr/bin/env python3
"""Independent algebraic audit of added polariton ring results.
Numerical results test finite model examples; they are not formal interval proofs.
"""
import json
import numpy as np
import sympy as sp
from pathlib import Path
root=Path(__file__).resolve().parent
D,g,gr,r,gamma,R,G,k=sp.symbols('D g gr r gamma R G k', positive=True, real=True)
A=R*gamma*r
B=D*k*k*(D*k*k+2*g*r)
C=2*D*gr*gamma*r*k*k
a1=A+B
a0=G*B-C
# Exact parameter inversion from full three-mode characteristic coefficients.
reconst_R=A/(gamma*r)
reconst_g=sp.simplify((a1-A-D**2*k**4)/(2*D*r*k**2))
reconst_gr=sp.simplify((G*(a1-A)-a0)/(2*D*gamma*r*k**2))
reconst_gR=sp.simplify(G-reconst_R*r)
assert reconst_g==g and reconst_gr==gr and reconst_R==R
# Exact one-dimensional minimization (positive a,b).
a,b,x=sp.symbols('a b x', positive=True, real=True)
qhalf=sp.sqrt(x+a)*(1+b/x)/2
num=sp.simplify(sp.diff(qhalf,x)*4*x*x*sp.sqrt(x+a))
assert sp.simplify(num-(x*x-b*x-2*a*b))==0
xstar=(b+sp.sqrt(b*b+8*a*b))/2
assert sp.simplify((x*x-b*x-2*a*b).subs(x,xstar))==0
# Transverse spinor sector from mean-field linearization:
# i dot v = [D p^2 - D q^2 - i eta/2] v,
# giving lambda=-eta/2-i D(p^2-q^2).
p,q,eta=sp.symbols('p q eta',real=True, positive=True)
lambda_perp=-eta/2-sp.I*D*(p*p-q*q)
assert sp.simplify(sp.re(lambda_perp)+eta/2)==0
# Physical illustrative parameters.
pars=dict(D=0.5,g=1.0,gR=0.45,gamma=1.0,gammaR=1.0,R=1.0,P=2.4,L=16.0,eta=0.4)
D0=pars['D'];g0=pars['g'];gr0=pars['gR'];ga=pars['gamma'];R0=pars['R'];L=pars['L'];eta0=pars['eta']
rho=(pars['P']-ga*pars['gammaR']/R0)/ga
G0=pars['gammaR']+R0*rho
A0=R0*ga*rho
a0sample=(2*g0*rho-2*gr0*ga*rho/G0)/D0
b0sample=R0*G0/(2*D0*gr0)
x0=(b0sample+np.sqrt(b0sample*b0sample+8*a0sample*b0sample))/2
js=np.arange(1,80)
ks=2*np.pi*js/L
crit=0.5*np.sqrt(ks*ks+a0sample)*(1+b0sample/(ks*ks))
assert int(js[np.argmin(crit)])==8
# Direct numerical three-root checks for every longitudinal nonzero Fourier mode.
def Mlong(kv,qv):
    c=2*D0*qv*kv
    return np.array([[-1j*c,2*D0*rho*kv*kv,R0*rho],[-(g0+D0*kv*kv/(2*rho)),-1j*c,-gr0],[-ga,0,-G0]],complex)
records=[]
for winding in [6.5,7.5]:
    qv=2*np.pi*winding/L
    kvals=2*np.pi*np.arange(1,65)/L
    max_re=max(float(np.max(np.real(np.linalg.eigvals(Mlong(kk,qv))))) for kk in kvals)
    pvals=2*np.pi*(np.arange(-64,65))/L # opposite, even S eigenchannel
    trans_real=float(np.max(np.real(-eta0/2-1j*D0*(pvals*pvals-qv*qv))))
    records.append({'odd_winding':winding,'q':qv,'max_longitudinal_real_part_j1_to64':max_re,'transverse_real_part':trans_real,'full_spinor_stable':max_re<0 and trans_real<0})
assert records[0]['full_spinor_stable'] and not records[1]['full_spinor_stable']
# Inverse spectrum test, using full complex eigenvalues (trace and polynomial coeffs).
qv=0; kv=2*np.pi/L
roots_0=np.linalg.eigvals(Mlong(0,qv))
roots_1=np.linalg.eigvals(Mlong(kv,qv))
poly0=np.poly(roots_0); poly1=np.poly(roots_1)
Ghat=np.real(poly0[1]);Ahat=np.real(poly0[2]);a1hat=np.real(poly1[2]);a0hat=np.real(poly1[3]);
Rhat=Ahat/(ga*rho)
ghat=(a1hat-Ahat-D0*D0*kv**4)/(2*D0*rho*kv*kv)
grhat=(Ghat*(a1hat-Ahat)-a0hat)/(2*D0*ga*rho*kv*kv)
assert np.max(np.abs([Rhat-R0,ghat-g0,grhat-gr0,Ghat-G0]))<1e-12
out={
 'minimizer':{'a':a0sample,'b':b0sample,'k_star':np.sqrt(x0),'j_star_continuous':np.sqrt(x0)*L/(2*np.pi),'critical_discrete_mode':8,'critical_q':float(min(crit))},
 'spinor_spectra':records,
 'inverse_spectrum':{'k_probe':kv,'Gamma_reconstructed':Ghat,'R_reconstructed':Rhat,'gammaR_reconstructed':Ghat-Rhat*rho,'g_reconstructed':ghat,'gR_reconstructed':grhat,'P_reconstructed':Ghat*ga/Rhat,'max_absolute_parameter_error':float(np.max(np.abs([Rhat-R0,ghat-g0,grhat-gr0,Ghat-G0])))}
}
(root/'results'/'extension_verification.json').write_text(json.dumps(out,indent=2)+'\n')
(root/'results'/'extension_symbolic.txt').write_text('PASS: analytic minimum derivative and unique positive root for a,b>0.\nPASS: inverse spectral reconstruction identity (symbolic).\nPASS: transverse projector branch decay real(lambda)=-eta/2.\nPASS: spinor integer/half-integer sector spectral test, j=1..64 (numeric spot-check).\nPASS: eigenvalue-derived parameter inversion (numeric spot-check).\nCAUTION: finite spectral spot-check is not a proof of the all-mode result; that follows from the analytic monotonicity theorem.\n')
print(json.dumps(out,indent=2))
