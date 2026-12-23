#!/usr/bin/env python3
"""Independent floating-point S-matrix check and figure for the R8 exact theorem.

The exact-RATIONAL proof is in r8_broadband_certificate.py. This script is
VISUALIZATION and cannot replace the uniform-in-parameter proof.
"""
import sys, json, math
from pathlib import Path
import numpy as np
from r7_connector import amplitudes
from r8_broadband_certificate import certificate
ROOT=Path(__file__).resolve().parents[1]

def run():
    cert=certificate()
    w0=2*math.pi
    k0=3*math.pi**2/2
    epss=np.linspace(-.002,.002,601)
    lines={}
    minval=(1.,None,None)
    maxflux=0.
    for delta in (-.0001,0.,.0001):
        samples=[]
        for eps in epss:
            result=amplitudes(w0*(1+float(eps)),K=k0*(1+delta))
            val=float(result['swapped'])
            samples.append(val)
            maxflux=max(maxflux,result['flux_defect'])
            if val<minval[0]: minval=(val,float(eps),delta)
        lines[str(delta)]=samples
    assert minval[0]>.9997
    out={'exact_rational_certified_lower':'> 0.9997',
         'numerical_sample_minimum':minval[0],
         'numerical_sample_at_frequency_relative':minval[1],
         'numerical_sample_at_K_relative':minval[2],
         'max_flux_defect':maxflux,
         'number_of_numerical_samples':int(len(epss)*len(lines)),
         'numerical_samples_not_a_continuum_certificate':True}
    (ROOT/'results'/'r8_broadband_numeric.json').write_text(json.dumps(out,indent=2)+'\n')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7,3.8))
    for key,label in [('-0.0001',r'$b4_K=-10^{-4}$'),('0.0',r'$b4_K=0$'),('0.0001',r'$b4_K=+10^{-4}$')]:
        # Avoid relying on special unicode in TeX math labels.
        label=label.replace('\x03b4',r'\delta')
        ax.plot(epss*100,100*np.asarray(lines[key]),label=label)
    ax.axhline(99.97,linestyle='--',color='0.2',lw=1.05,label='R8 exact uniform lower bound')
    ax.set(xlabel=r'Frequency detuning $100(\omega/\omega_0-1)$ (%)',
           ylabel='Swapped-port efficiency (%)',ylim=(99.94,100.008))
    ax.legend(loc='lower center',fontsize=8,ncol=2)
    ax.grid(alpha=.23)
    fig.tight_layout()
    fig.savefig(ROOT/'figures'/'fig16_r8_certified_broadband.pdf')
    plt.close(fig)
    return out

if __name__=='__main__':print(json.dumps(run(),indent=2))
