#!/usr/bin/env python3
"""Projected nonlocal BCS condensation free energy, gauge-phase stiffness."""
from r21_microscopic_witness import setup,meanfield,KB,T,DENSITY
import numpy as np,json
from scipy.special import expit
from pathlib import Path

def test(N):
    dat,z=meanfield(N,return_field=True)
    a=setup(N);theta=KB*T;mu=dat['mu_SC_eV'];muN=dat['mu_normal_eV'];xi=a['eps']-mu
    Ek=np.sqrt(xi*xi+z*z); gapF=z*np.tanh(Ek/(2*theta))/(2*Ek)
    const_interaction=float(np.mean(z*gapF))
    SC=float(np.mean(xi-Ek-2*theta*np.logaddexp(0,-Ek/theta))+const_interaction+mu*DENSITY)
    xn=a['eps']-muN
    normal=float(-2*theta*np.mean(np.logaddexp(0,-xn/theta))+muN*DENSITY)
    from scipy.special import expit
    # For phase winding twist on a solid torus; branch locked by holonomy.
    def twistF(axis,h):
        k=2*np.pi*np.arange(N)/N;v=[1,1,1];v[axis]=N
        cos=np.cos(k).reshape(v);sin=np.sin(k).reshape(v)
        t=a['hopping'][axis]
        barxi=xi+2*t*cos*(1-np.cos(h))
        shift=2*t*sin*np.sin(h)
        EE=np.sqrt(barxi**2+z**2)
        lP=np.logaddexp(0,-(EE+shift)/theta)
        lM=np.logaddexp(0,-(EE-shift)/theta)
        F=z*(1-expit(-(EE+shift)/theta)-expit(-(EE-shift)/theta))/(2*EE)
        return float(np.mean(barxi-EE-theta*(lP+lM))+const_interaction+mu*DENSITY)
    rows=[]
    for ax in range(3):
        for h in (.001,.002,.004):
            curvature=(twistF(ax,h)+twistF(ax,-h)-2*SC)/(h*h)
            rows.append(dict(axis=ax,phase=h,stiffness_eV=curvature))
    dat.update(dict(SC_free_energy_per_cell_eV=SC,normal_free_energy_per_cell_eV=normal,
        condensation_free_energy_difference_per_cell_eV=SC-normal,
        peierls_twist_fixedDelta_results=rows))
    return dat

if __name__=='__main__':
  res=[]
  for n in (32,48,64,96):
   d=test(n);res.append(d)
   print(n,'condensation energy',d['condensation_free_energy_difference_per_cell_eV'], 'K x/y/z 0.002', [round(t['stiffness_eV'],9) for t in d['peierls_twist_fixedDelta_results'] if t['phase']==.002],flush=True)
  (Path(__file__).resolve().parent.parent/'results'/'r21_free_energy.json').write_text(json.dumps({'data':res},indent=2))
