"""One-excitation Markov cycle using R06 discrete full-vector estimates.
On-shell coherent exchange convention, not the full principal-value Lamb shift.
Rates / Gamma0, times * Gamma0. Uniform extra population loss is a design input.
"""
import numpy as np, json
from scipy.linalg import expm
from pathlib import Path
from r06_wave import form
D=Path(__file__).resolve().parent
rows=json.loads((D/'r06_wave.json').read_text())['rows']
b,d=[next(r for r in rows if r['n']==12 and r['q']==1 and r['mode']==m) for m in (0,16)]
N=32; l=np.arange(1,N); dist=2*1.25*np.sin(np.pi*l/N)
k=np.exp(1j*dist)/(4*np.pi*dist)*(1+1j/dist-1/dist**2)*form(1)**2
vac=-3*np.pi*k.real
E=np.array([np.sum(vac),np.dot(vac,(-1.)**l)])+np.array([b['shift_scatter_on_shell_Gamma0'],d['shift_scatter_on_shell_Gamma0']])
E=E-E.mean(); tw=1.; ts=1000.; g=10000.; tp=np.pi/(2*g)
results=[]
for nr in (0.,1e-6,1e-5,1e-4):
    rates=np.array([b['total'],d['total']])+nr
    G=-np.diag(rates/2)-1j*np.diag(E)
    U=expm((G-1j*g*np.array([[0,1],[1,0]]))*tp)
    storage=np.diag(np.exp(np.diag(G)*ts)); amplitude=(U@storage@U)[0,0]
    for aperture,frac in [('sphere',1.),('opposed_cones',b['beta_cones']/b['beta'])]:
        pw=b['R']*frac/rates[0]*(-np.expm1(-rates[0]*tw))
        eta=pw**2*abs(amplitude)**2
        results.append(dict(aperture=aperture,nr_over_Gamma0=nr,g_over_Gamma0=g,pulse_time_Gamma0=tp,write_read_time_Gamma0=tw,storage_time_Gamma0=ts,write_probability=pw,transfer_storage_probability=abs(amplitude)**2,cycle=eta,average_qubit_fidelity=(3+eta+2*np.sqrt(eta))/6))
# no intermediate projection; explicit numerical contraction check
assert np.linalg.norm(U,2)<=1+1e-12
assert all(0<=r['cycle']<=1 for r in results)
res=dict(note=__doc__,coherent_splitting_over_Gamma0=float(E[0]-E[1]),bright_R=b['R'],bright_D=b['D'],dark_D=d['D'],rows=results)
(D/'r06_cycle.json').write_text(json.dumps(res,indent=2)); print(json.dumps(res,indent=2))
