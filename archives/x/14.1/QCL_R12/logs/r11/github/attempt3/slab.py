import json, math, meep as mp
n, d, f = 2., .37, 1.
r01 = (1-n)/(1+n)
phase = complex(math.cos(4*math.pi*n*d*f), math.sin(4*math.pi*n*d*f))
Rexact = abs(r01*(1-phase)/(1-r01*r01*phase))**2
def trial(res, slab):
    geo = [mp.Block(center=mp.Vector3(),size=mp.Vector3(mp.inf,mp.inf,d),material=mp.Medium(index=n))] if slab else []
    sim=mp.Simulation(cell_size=mp.Vector3(.5,.5,6),geometry=geo,
        boundary_layers=[mp.PML(1,direction=mp.Z)],
        sources=[mp.Source(mp.GaussianSource(f,fwidth=.4),component=mp.Ex,center=mp.Vector3(0,0,-1.7),size=mp.Vector3(.5,.5,0))],
        resolution=res,dimensions=3,k_point=mp.Vector3())
    a=sim.add_flux(f,0,1,mp.FluxRegion(center=mp.Vector3(0,0,-1),size=mp.Vector3(.5,.5,0)))
    b=sim.add_flux(f,0,1,mp.FluxRegion(center=mp.Vector3(0,0,1),size=mp.Vector3(.5,.5,0)))
    return sim,a,b
rows=[]
for res in (20,32):
    sim,a,b=trial(res,False)
    sim.run(until_after_sources=50)
    inc=mp.get_fluxes(a)[0]; data=sim.get_flux_data(a); sim.reset_meep()
    sim,a,b=trial(res,True)
    sim.load_minus_flux_data(a,data)
    sim.run(until_after_sources=50)
    R=-mp.get_fluxes(a)[0]/inc; T=mp.get_fluxes(b)[0]/inc
    sim.reset_meep()
    rows.append(dict(res=res,R=R,T=T,energy_error=abs(R+T-1),R_error=abs(R-Rexact)))
result=dict(scope="generic lossless dielectric slab, periodic transverse plane, not a QCL",version=mp.__version__,R_exact=Rexact,rows=rows)
print(json.dumps(result,indent=2))
with open("evidence/result.json","w") as out: json.dump(result,out,indent=2)
assert rows[-1]["energy_error"]<.02 and rows[-1]["R_error"]<.03
