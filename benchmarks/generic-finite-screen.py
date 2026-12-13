"""Generic finite PEC plate, 3x3 apertures, open transverse boundaries.
Wavelength units; finite Gaussian current sheet, receiver net flux relative
to identical no-plate run. Not an infinite-panel transmission coefficient.
"""
from pathlib import Path
import numpy as np, meep as mp, json
mp.verbosity(0)
fc,df,N=1.,.16,9
def run(res,mode):
    geo=[]
    if mode!='reference':
        geo=[mp.Block(size=mp.Vector3(.8,.8,.40),material=mp.metal)]
        if mode=='apertures':
            geo += [mp.Block(center=mp.Vector3(i*.20,j*.20),size=mp.Vector3(.16,.16,.40+2/res),material=mp.air) for i in [-1,0,1] for j in [-1,0,1]]
    sim=mp.Simulation(cell_size=mp.Vector3(2.6,2.6,3.2),resolution=res,
      boundary_layers=[mp.PML(.45)],geometry=geo,
      symmetries=[mp.Mirror(mp.X,phase=-1),mp.Mirror(mp.Y,phase=1)],
      sources=[mp.Source(mp.GaussianSource(fc,fwidth=df),component=mp.Ex,center=mp.Vector3(z=-.95),size=mp.Vector3(1.6,1.6,0),amp_func=lambda p:np.exp(-(p.x*p.x+p.y*p.y)/.22**2))])
    f1=sim.add_flux(fc,df,N,mp.FluxRegion(center=mp.Vector3(z=.65),size=mp.Vector3(.6,.6,0)))
    f2=sim.add_flux(fc,df,N,mp.FluxRegion(center=mp.Vector3(z=.65),size=mp.Vector3(1.2,1.2,0)))
    sim.run(until_after_sources=35)
    f=mp.get_flux_freqs(f1);a=np.array(mp.get_fluxes(f1));b=np.array(mp.get_fluxes(f2))
    sim.reset_meep()
    return np.array(f),a,b
rows=[]
for res in [25,35]:
    f,a0,b0=run(res,'reference')
    assert np.all(a0>0) and np.all(b0>0)
    for mode in ['solid','apertures']:
        _,a,b=run(res,mode)
        row=dict(resolution=res,mode=mode,f=f.tolist(),ref_small=a0.tolist(),ref_large=b0.tolist(),small=a.tolist(),large=b.tolist(),ratio_small=(a/a0).tolist(),ratio_large=(b/b0).tolist())
        rows.append(row);print(row,flush=True);Path('evidence/finite_screen.json').write_text(json.dumps(rows,indent=2))
print('Meep',mp.__version__)
