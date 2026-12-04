"""Dimensionless 3D periodic PEC aperture benchmark (normal incidence).
Wavelength unit=1. Square opening .16, pitch .20, thickness .40.
No private design data. Finite panel edges and seams are not represented.
"""
import meep as mp, numpy as np, json
from pathlib import Path
mp.verbosity(0)
fc,df,N=1.,.16,9
pitch,opening,L=.20,.16,.40
def run(res,geometry,minus=None):
    sim=mp.Simulation(cell_size=mp.Vector3(pitch,pitch,5),resolution=res,dimensions=3,
        boundary_layers=[mp.PML(.75,direction=mp.Z)],k_point=mp.Vector3(),
        sources=[mp.Source(mp.GaussianSource(fc,fwidth=df),component=mp.Ex,center=mp.Vector3(z=-1.55),size=mp.Vector3(pitch,pitch,0))],
        geometry=geometry)
    r=sim.add_flux(fc,df,N,mp.FluxRegion(center=mp.Vector3(z=-1.1),size=mp.Vector3(pitch,pitch,0)))
    t=sim.add_flux(fc,df,N,mp.FluxRegion(center=mp.Vector3(z=1.1),size=mp.Vector3(pitch,pitch,0)))
    if minus is not None:sim.load_minus_flux_data(r,minus)
    sim.run(until_after_sources=55)
    f=np.array(mp.get_flux_freqs(t));R=np.array(mp.get_fluxes(r));T=np.array(mp.get_fluxes(t))
    data=sim.get_flux_data(r) if minus is None else None
    sim.reset_meep()
    return f,R,T,data
rows=[]
for res in (50,75):
    f,_,inc,data=run(res,[])
    geo=[mp.Block(size=mp.Vector3(mp.inf,mp.inf,L),material=mp.metal),
         mp.Block(size=mp.Vector3(opening,opening,L+2/res),material=mp.air)]
    _,rf,tf,_=run(res,geo,data)
    R,T=-rf/inc,tf/inc
    row=dict(resolution=res,f=f.tolist(),R=R.tolist(),T=T.tolist(),max_T=float(T.max()),max_balance=float(np.max(abs(R+T-1))))
    rows.append(row);print(row,flush=True)
    Path('evidence/results.json').write_text(json.dumps(rows,indent=2))
print('Meep',mp.__version__,flush=True)
