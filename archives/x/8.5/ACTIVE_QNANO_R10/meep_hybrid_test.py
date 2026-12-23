#!/usr/bin/env python3
"""Exploratory passive directional coupler only; not executed in R9.
Units: micrometers and c=1. All indices and lateral dimensions are assumptions.
Run in a private research environment with PyMeep 1.36.0.
No spin, temporal sorting, material dispersion or measured device is represented.
"""
import argparse, json, math
import meep as mp
import numpy as np
p=argparse.ArgumentParser()
p.add_argument('--resolution', type=int, default=32)
p.add_argument('--length', type=float, default=5.0)
p.add_argument('--gap', type=float, default=0.25)
p.add_argument('--pml', type=float, default=1.0)
p.add_argument('--after', type=float, default=150.0)
a=p.parse_args()
assert a.resolution>0 and a.length>0 and a.gap>0 and a.pml>0
w,h=0.45,0.30
n_core,n_bg=2.20,1.45
lam=0.91; f0=1/lam
sep=w+a.gap; yc=sep/2
lead=2.0; xlen=a.length+2*lead+2*a.pml
cell=mp.Vector3(xlen,4+2*a.pml,2.8+2*a.pml)
xsource=-a.length/2-lead/2; xmonitor=a.length/2+lead/2
# Two uniform parallel strip guides are used throughout the periodic longitudinal
# eigenmode region. A localized source launches a superposition of supermodes.
# This is not a calibrated two-port splitter or a separated-lead geometry.
geometry=[mp.Block(center=mp.Vector3(y=s*yc),size=mp.Vector3(mp.inf,w,h),material=mp.Medium(index=n_core)) for s in (-1,1)]
sources=[mp.Source(mp.GaussianSource(f0,fwidth=0.2*f0),component=mp.Ey,center=mp.Vector3(xsource,yc,0))]
sim=mp.Simulation(cell_size=cell,boundary_layers=[mp.PML(a.pml)],geometry=geometry,
    default_material=mp.Medium(index=n_bg),sources=sources,resolution=a.resolution)
# The disjoint half-plane power regions are diagnostic fluxes, NOT port-mode powers.
whole=sim.add_mode_monitor(f0,0,1,mp.ModeRegion(center=mp.Vector3(xmonitor),size=mp.Vector3(0,4,2.8)))
fl=[sim.add_flux(f0,0,1,mp.FluxRegion(center=mp.Vector3(xmonitor,s),size=mp.Vector3(0,2,2.8))) for s in (-1,1)]
sim.run(until_after_sources=a.after)
coeff=sim.get_eigenmode_coefficients(whole,[1,2])
result={'scope':'exploratory diagnostic, no normalized independent access ports or verified error bounds',
 'meep':str(mp.__version__),'parameters':vars(a),'width_um':w,'height_um':h,
 'n_core':n_core,'n_background':n_bg,'wavelength_um':lam,'center_separation_um':sep,
 'cell_um':[cell.x,cell.y,cell.z],'source_x_um':xsource,'monitor_x_um':xmonitor,
 'halfplane_flux': [float(mp.get_fluxes(z)[0]) for z in fl],
 'total_flux':float(mp.get_fluxes(whole)[0]),
 'supermode_coefficients_real':np.real(coeff.alpha).tolist(),
 'supermode_coefficients_imag':np.imag(coeff.alpha).tolist()}
print(json.dumps(result,indent=2))
