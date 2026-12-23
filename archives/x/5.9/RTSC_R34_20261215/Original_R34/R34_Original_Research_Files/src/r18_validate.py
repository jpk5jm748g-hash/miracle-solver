#!/usr/bin/env python3
"""Independent numeric assertions and finite-dimensional dual consistency tests for R18."""
import json, sys
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.constants import Boltzmann, elementary_charge
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'src'))
import r18_retarded_bound as model
data=json.loads((ROOT/'results/r18_retarded_bound.json').read_text())
b=data['base'];g=b['g_eV'];O=b['phonon_eV'];T=300.;theta=Boltzmann*T/elementary_charge
assert abs(b['kBT_eV']-theta)<1e-14
assert b['universal_300K_eigenvalue_upper']<.02
assert b['strongest_profile_300K_eigenvalue_upper']<.523
assert abs(b['universal_Tc_upper_K']-5.755893348439646)<1e-10
assert abs(b['g_min_300K_eV']-.397069882845717)<1e-10
# Independent 75-digit theta function calculation for the genuinely infinite lattice.
mp.mp.dps=75
sig=mp.mpf('0.85')
A=mp.jtheta(3,0,mp.exp(-1/(sig*sig)))
B=mp.jtheta(3,0,mp.exp(-1/(2*sig*sig)))
s2_exact=(A/B**2)**3
assert abs(float(s2_exact)-b['local_l2_sq'])<2e-16
# Certified rapidly decreasing Gaussian series tail using first omitted term and ratio.
J=12
for a in [1/(sig*sig),1/(2*sig*sig)]:
    tail=2*mp.exp(-a*(J+1)**2)/(1-mp.exp(-a*(2*J+3)))
    assert tail < mp.mpf('1e-45')
# Verify Gaussian width dependence and profile bounds.
for row in data['gaussian_width_sweep']:
    assert 0<row['l2_sq']<=1
    assert 0<=row['nearest_overlap']<=row['l2_sq']
    assert row['universal_300K_eigenvalue_upper']<=b['strongest_profile_300K_eigenvalue_upper']*(1+1e-13)
    assert row['universal_Tc_bound_K']<160
    assert row['g_min_300K_eV']>=b['g_min_300K_for_delta_profile_eV']*(1-1e-13)
    assert row['vacuum_hopping_at_gmin']<=1.+1e-12
# Independent Fourier convolution check: eigenvalues = Gaussian autocorrelation in real space.
for N in [4,6,12]:
    w,s2,_=model.gauss(N,.85)
    qkernel=np.abs(np.fft.fftn(w))**2
    c=np.fft.fftn(qkernel).real/N**3
    assert abs(c[0,0,0]-s2)<1e-14
    assert np.min(c)>-2e-14
    assert np.max(c)<=s2+1e-14
    # for any complex function f(k), the normalized pair-convolution is PSD.
    rng=np.random.default_rng(N)
    x=rng.normal(size=(N,)*3)+1j*rng.normal(size=(N,)*3)
    cx=np.fft.ifftn(np.fft.fftn(x)*c)
    assert np.vdot(x,cx).real >0
    assert np.linalg.norm(cx) <= s2*np.linalg.norm(x)*(1+1e-13)
# Exact independent positive-frequency symmetric kernel for an N=4, M=2 sample.
N=4;M=2
w,s2,_=model.gauss(N,.85)
xi,mu=model.band(N)
oms=(2*np.arange(M)+1)*np.pi*theta
sc=np.array([1/np.sqrt(xi**2+x*x) for x in oms])
qker=np.abs(np.fft.fftn(w))**2
nq=N**3
X=np.indices((N,N,N)).reshape(3,-1).T
qmat=np.empty((nq,nq))
for i,ki in enumerate(X):
    for j,kj in enumerate(X):
        qmat[i,j]=qker[tuple((ki-kj)%N)]/nq
full=np.empty((M*nq,M*nq))
for n in range(M):
  for m in range(M):
    fac=theta*2*g*g*O*(1/(O**2+(oms[n]-oms[m])**2)+1/(O**2+(oms[n]+oms[m])**2))
    full[n*nq:(n+1)*nq,m*nq:(m+1)*nq]=fac*sc[n].reshape(-1)[:,None]*qmat*sc[m].reshape(-1)[None,:]
assert np.max(abs(full-full.T))<3e-15
edense=np.linalg.eigvalsh(full)
assert edense[0]>-5e-13
info=model.kernel_matrix(N,M)
assert abs(info['leading_eigenvalue']-edense[-1])<3e-8
# The infinite fermionic Matsubara sum is precisely 1/(4 k_B T).
om=np.array([(2*n+1)*np.pi*theta for n in range(-50000,50000)])
partial=theta*np.sum(1/om**2)
assert 0 < 1/(4*theta)-partial < 5e-5
# Nonlinear quadratic-form bound tested with complex random frequency blocks.
rng=np.random.default_rng(481)
indices=np.arange(-3,3)
fn=(2*indices+1)*np.pi*theta
V0=2*g*g/O
qs=np.abs(np.fft.fftn(model.gauss(4,.85)[0]))**2
cov=np.fft.fftn(qs).real/(4**3)
# For a random u, <u, A u> <= Lambda * sum |omega_n u_n|^2.
for trial in range(35):
    u=rng.normal(size=(len(fn),4,4,4))+1j*rng.normal(size=(len(fn),4,4,4))
    cu=np.fft.ifftn(np.fft.fftn(u,axes=(1,2,3))*cov[None],axes=(1,2,3))
    fmat=theta*2*g*g*O/(O**2+(fn[:,None]-fn[None,:])**2)
    Au=np.tensordot(fmat,cu,axes=([1],[0]))
    energy=np.vdot(u,Au).real
    norm=np.sum((fn[:,None,None,None]**2)*abs(u)**2)
    assert energy<=b['universal_300K_eigenvalue_upper']*norm*(1+1e-12)
# Infinite-normal-propagator no-gap spectral upper bound vs computed truncated eigenvalues.
for row in data['finite_grid_even_frequency_fft']+data['fixed_grid_N16_frequency_convergence']:
    assert 0<row['leading_eigenvalue']<row['certified_bandindependent_upper_bound']<1
    assert row['leading_eigen_residual_L2']<1e-7
    assert row['power_iterations']>10
rows=data['fixed_grid_N16_frequency_convergence']
assert all(rows[i]['leading_eigenvalue'] < rows[i+1]['leading_eigenvalue']+2e-12 for i in range(len(rows)-1))
print('R18 PASS — independent theta-function summation at 75 digits, exact finite-matrix spectral test,')
print('35 complex random all-frequency quadratic-form tests, 3 convolution checks, infinite Matsubara identity,')
print('Gaussian width bounds, 12 FFT spectral scans, analytic 300 K no-gap inequality.')
print('R18 fully coupled physical G,D,Phi,Gamma, bulk Meissner and ambient-pressure crystal: NOT CLOSED.')
