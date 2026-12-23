#!/usr/bin/env python3
"""R06 exact seam-crossing slope, quantitative isolation, and thermal readout.
Symbolic identities check special finite cases; proofs are in manuscript.tex.
"""
import json, math
from pathlib import Path
import numpy as np
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent

def matrix(mu,gs,s):
    L=len(mu)
    b=np.diag(-np.array(mu,dtype=float))
    for j in range(L-1): b[j+1,j]=gs[j]
    b[0,-1]=s*gs[-1]
    return b

def profiles(mu,gs):
    L=len(mu)
    u=np.ones(L);v=np.ones(L)
    for j in range(1,L):u[j]=u[j-1]*mu[j-1]/gs[j-1]
    for j in range(L-2,-1,-1):v[j]=v[j+1]*mu[j+1]/gs[j]
    return u,v

def evaluate(mu,gs):
    mu=np.asarray(mu,dtype=float);gs=np.asarray(gs,dtype=float)
    ss=float(np.prod(mu/gs))
    b=matrix(mu,gs,ss)
    u,v=profiles(mu,gs)
    kap=float(gs[-1]/(np.linalg.norm(u)*np.linalg.norm(v)))
    sv=np.sort(np.linalg.svd(b,compute_uv=False))
    assert np.linalg.norm(b.T@u)<1e-9
    assert np.linalg.norm(b@v)<1e-9
    assert sv[0]<1e-9 and sv[1]>0
    return ss,kap,float(sv[1]),u,v

def exact_checks():
    fixtures = [
      ([sp.Rational(1,2),sp.Rational(-3,4),sp.Rational(2,3)], [sp.Integer(2),sp.Rational(3,2),sp.Rational(5,3)]),
      ([sp.Rational(0),sp.Rational(5,7),sp.Rational(-1,3),sp.Rational(7,8)], [sp.Integer(2),sp.Rational(4,3),sp.Rational(3,2),sp.Rational(7,3)]),
      ([sp.Rational(5,4),sp.Rational(2,3),sp.Rational(-3,5),sp.Rational(1,2),sp.Rational(3,4)], [sp.Integer(2),sp.Integer(2),sp.Integer(3),sp.Rational(5,2),sp.Rational(3,2)]),
    ]
    reports=[]
    for mu, gs in fixtures:
      L=len(mu);ss=sp.prod(mu)/sp.prod(gs)
      B=sp.diag(*[-x for x in mu])
      for j in range(L-1):B[j+1,j]=gs[j]
      B[0,L-1]=ss*gs[-1]
      u=sp.ones(L,1);v=sp.ones(L,1)
      for j in range(1,L):u[j]=sp.cancel(u[j-1]*mu[j-1]/gs[j-1])
      for j in range(L-2,-1,-1):v[j]=sp.cancel(v[j+1]*mu[j+1]/gs[j])
      assert B.T*u==sp.zeros(L,1)
      assert B*v==sp.zeros(L,1)
      assert B.rank()==L-1
      assert B.det()==0
      dB=sp.zeros(L); dB[0,L-1]=gs[-1]
      assert sp.simplify((u.T*dB*v)[0]-gs[-1])==0
      reports.append({'length':L,'s_star':str(ss),'left_mode':list(map(str,u)),'right_mode':list(map(str,v)), 'PASS':True})
    return reports

def finite_test():
  mu=np.array([1.6,1.9,1.5,1.8,1.4,1.7,1.9,1.6])
  gs=np.full(8,2.)
  ss,kappa,gamma,u,v=evaluate(mu,gs)
  finite=[]
  for delta in [1e-3,1e-4,1e-5,1e-6]:
    emin=float(min(np.linalg.svd(matrix(mu,gs,ss+delta),compute_uv=False)))
    finite.append({'delta':delta,'lowest_energy':emin,'slope_ratio':emin/(delta*kappa)})
  assert abs(finite[-1]['slope_ratio']-1)<1e-5
  assert abs(ss-0.2319786)<1e-12
  assert abs(kappa-0.635549395276781)<1e-12
  return {'s_star':ss,'kappa':kappa,'spectral_gap_at_crossing':gamma,'finite_differences':finite},ss,kappa

def uniform_test():
  L=64;g=2.;rho=.75;mu=np.array([.45]*L);gs=np.full(L,g)
  s,kappa,gamma,u,v=evaluate(mu,gs)
  assert abs(s)<rho**L
  assert g*(1-rho*rho)<=kappa+1e-12<=g+1e-12
  gamma_cert=g*(1-rho-rho**L)
  assert gamma>=gamma_cert-1e-10
  # Max local Gaussian tail with no independence assumption.
  sigma=.2; prob=max(0.,1-2*L*math.exp(-(rho*g-.45)**2/(2*sigma*sigma)))
  assert 0<prob<1
  return {'L':L,'g':g,'rho':rho,'mu0':.45,'sigma':sigma,
          'seam_abs_max':rho**L,'kappa_lower':g*(1-rho*rho),
          'spectral_gap_lower':gamma_cert,'Gaussian_event_probability_lower':prob,
          'direct_kappa':kappa,'direct_s_star':s,'direct_gamma':gamma}

def figures(s,kappa):
  xs=np.linspace(s-.045,s+.045,361)
  mu=np.array([1.6,1.9,1.5,1.8,1.4,1.7,1.9,1.6]);gs=np.ones(8)*2.
  energies=np.array([min(np.linalg.svd(matrix(mu,gs,z),compute_uv=False)) for z in xs])
  fig,ax=plt.subplots(figsize=(7.4,3.55))
  ax.plot(xs,energies,label='Exact smallest BdG excitation')
  ax.plot(xs,kappa*np.abs(xs-s),linestyle='--',label='Exact linear slope near $s_*$')
  ax.axvline(s,linestyle=':',linewidth=1,label='Exact $s_*$')
  ax.set(xlabel='Signed hopping-and-pairing seam $s$',ylabel='Energy / $t$')
  ax.grid(alpha=.2);ax.legend(fontsize=8,frameon=False)
  fig.tight_layout();fig.savefig(ROOT/'figures'/'r06_exact_slope.pdf');plt.close(fig)
  fig,ax=plt.subplots(figsize=(7.4,3.55))
  delta=np.linspace(-.06,.06,400)
  for beta in [10,30,80]:
    force=(kappa/2)*np.tanh(beta*kappa*delta/2)
    ax.plot(delta,force,label=rf'$\beta t={beta}$')
  ax.plot(delta,.5*kappa*np.sign(delta),linestyle=':',label='Zero-temperature limit')
  ax.set(xlabel='$s-s_*$',ylabel='Isolated-level generalized force / $t$')
  ax.grid(alpha=.2);ax.legend(fontsize=8,frameon=False)
  fig.tight_layout();fig.savefig(ROOT/'figures'/'r06_thermal_crossover.pdf');plt.close(fig)

def main():
  tests=exact_checks();f,s,k=finite_test();u=uniform_test();figures(s,k)
  data={'theorem':'Exact ring spectral-flow slope and parity-equilibrium response',
        'symbolic':tests,'finite_8_site':f,'uniform_64_site':u,
        'notes':['s is a signed hopping/pairing seam, not an uncalibrated flux',
                 'Equilibrium response assumes parity relaxation',
                 'Identical response can be produced by a trivial local Andreev crossing'],
        'status':'PASS'}
  (ROOT/'r06_verification_results.json').write_text(json.dumps(data,indent=2)+'\n')
  print(json.dumps(data,indent=2))
if __name__=='__main__':main()
