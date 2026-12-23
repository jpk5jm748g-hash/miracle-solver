import meep as mp
import numpy as np
import json, math
mp.verbosity(0)
# Generic lossless isotropic slab in air, length units arbitrary.
# Three-dimensional Yee cell, transverse periodicity, normal incidence.
n=2.0; d=0.4; f=1.0
def run(res, slab, incident=None):
    sim=mp.Simulation(cell_size=mp.Vector3(6,0.5,0.5), resolution=res, k_point=mp.Vector3(0,0,0),
        boundary_layers=[mp.PML(1,direction=mp.X)],
        geometry=[mp.Block(size=mp.Vector3(d,mp.inf,mp.inf),material=mp.Medium(index=n))] if slab else [],
        sources=[mp.Source(mp.GaussianSource(f,fwidth=0.4),component=mp.Ey,
        center=mp.Vector3(-1.6),size=mp.Vector3(0,0.5,0.5))])
    refl=sim.add_flux(f,0,1,mp.FluxRegion(center=mp.Vector3(-0.9),size=mp.Vector3(0,0.5,0.5)))
    tran=sim.add_flux(f,0,1,mp.FluxRegion(center=mp.Vector3(1.0),size=mp.Vector3(0,0.5,0.5)))
    if incident is not None: sim.load_minus_flux_data(refl,incident)
    sim.run(until_after_sources=80)
    result=(mp.get_fluxes(refl)[0],mp.get_fluxes(tran)[0],sim.get_flux_data(refl))
    sim.reset_meep()
    return result
rows=[]
T_exact=1/(1+((n*n-1)**2/(4*n*n))*math.sin(2*math.pi*n*d*f)**2)
for res in (16,24,32,48):
    _,inc,data=run(res,False)
    reflected,transmitted,_=run(res,True,data)
    R=-reflected/inc; T=transmitted/inc
    rows.append(dict(resolution=res,R=R,T=T,balance=R+T,
        abs_error=abs(T-T_exact),incident_flux=inc))
result=dict(solver=str(mp.__version__),T_exact=T_exact,rows=rows,
    scope="generic slab; not an integrated chip or interval certificate")
print(json.dumps(result,indent=2))
with open('result/results.json','w') as out: json.dump(result,out,indent=2)
assert all(np.isfinite(r['T']) for r in rows)
assert abs(rows[-1]['balance']-1)<0.03 and rows[-1]['abs_error']<0.03
