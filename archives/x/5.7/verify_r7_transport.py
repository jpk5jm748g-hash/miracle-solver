#!/usr/bin/env python3
"""Independent finite-sector Abel response, atomic charge gap and multi-mode cutoff bounds."""
import json, math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import verify_r5_control as RC
from verify_mott import pulse
from scipy.integrate import solve_ivp
OUT=Path('results')
def cutoff(a,M):
    # a= (sum |g_j|^2||X_j||^2)^.5 T/hbar for all vacuum modes
    p=a**M/math.sqrt(math.factorial(M));return p*(1+math.sqrt(M)*a/(M+1))
def run():
    m=RC.matrices(); H=m['Hu']+m['Hc'];J=-m['Hs'];K=-m['Hc'];E,V=eigh(H);p0=m['ground'];
    def rhs(t,p):
        a,_=pulse(t,.42,.85,6.112484015);return -1j*(m['Hu']+np.cos(a)*m['Hc']+np.sin(a)*m['Hs'])@p
    pf=solve_ivp(rhs,(-6.8,6.8),p0,rtol=2e-12,atol=2e-14,method='DOP853').y[:,-1];pf/=np.linalg.norm(pf)
    pp=abs(V.conj().T@pf)**2; en=pp@E
    def gibbs(beta):
        q=np.exp(-beta*(E-E.min()));return q/q.sum()
    beta=brentq(lambda b:gibbs(b)@E-en,0,10);q=gibbs(beta);pg=np.zeros(len(E));pg[0]=1
    Je=V.conj().T@J@V;Ke=np.diag(V.conj().T@K@V).real; i,j=np.triu_indices(len(E),1);de=E[j]-E[i]; assert min(de)>1e-10
    etas=np.geomspace(.025,8,120); rows=[]; summary={}
    for name,p in [('ground',pg),('pump',pp),('gibbs',q)]:
        w=2*(p[i]-p[j])*abs(Je[i,j])**2/de; k=float(p@Ke); Dr=float(k-w.sum())
        def sigma(t):return k-np.dot(w,1-np.cos(de*t))
        def sig(eta):return Dr+np.dot(w,eta**2/(eta**2+de**2))
        checks=[]
        for eta in (.25,.5,1.,2.,4.):
            # finite integration and explicit finite-sector tail bound
            T=45/eta; n=float(quad(lambda t:eta*np.exp(-eta*t)*sigma(t),0,T,epsabs=1e-10,limit=1500)[0]); tail=(abs(Dr)+sum(abs(w)))*np.exp(-eta*T)
            checks.append(dict(eta=eta,scaled_abel=sig(eta),independent_integral=n,tail_bound=tail,error=abs(n-sig(eta))))
        assert max(z['error'] for z in checks)<1e-8
        summary[name]=dict(K=k,D=Dr,checks=checks);rows.append([sig(e) for e in etas])
    ar=np.c_[etas,np.array(rows).T];np.savetxt(OUT/'r7_abel.csv',ar,delimiter=',',header='eta,ground_eta_sigma,pump_eta_sigma,gibbs_eta_sigma',comments='')
    # All independent local modes: analytic uniform full-oscillator truncation bound for vacuum.
    a=np.sqrt(8)*.01*2; cut={str(M):cutoff(a,M) for M in range(1,9)}
    # Atomic exact local energies after displacement for two electron spin species.
    # E0=E2-U=-lambda, E1=0. N sites, half filling when U>2 lambda.
    U=12.;g=.35;Om=1.;lam=g*g/Om;atomic_gap=U-2*lam
    summary.update(vacuum_cutoff_a=a,vacuum_cutoff_bounds=cut,atomic_gap=atomic_gap,all_assertions_passed=True)
    (OUT/'r7_transport.json').write_text(json.dumps(summary,indent=2)+'\n');
    fig,ax=plt.subplots(figsize=(7.2,3.8));
    for x,name in zip(rows,['Ground','Dephased pump','Energy-matched Gibbs']):ax.semilogx(etas,x,label=name)
    ax.axhline(0,color='black',lw=.6);ax.set(xlabel='Abel resolution eta (t_h/hbar)',ylabel='eta times regulated conductivity (t_h)');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(OUT/'figure18_abel_resolution.png',dpi=170);plt.close(fig)
    print(json.dumps(summary,indent=2));print('R7 TRANSPORT PASS')
if __name__=='__main__':run()
