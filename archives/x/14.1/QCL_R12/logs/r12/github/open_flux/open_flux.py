import json, math, meep as mp
# All dimensions dimensionless in units of a reference wavelength.
# Generic invented benchmark; no confidential QCL geometry or electronic data.
w,l,h,t,n=.5,1.25,.25,.125,3.
f0=1.
def run(res,pml,clearance,after):
    full=(w,l,h+2*t)
    cell=mp.Vector3(*(a+2*(clearance+pml) for a in full))
    geo=[mp.Block(size=mp.Vector3(w,l,h),material=mp.Medium(index=n))]
    for s in [-1,1]:
        geo.append(mp.Block(center=mp.Vector3(0,0,s*(h+t)/2),size=mp.Vector3(w,l,t),material=mp.metal))
    src=mp.Source(mp.GaussianSource(f0,fwidth=.6),component=mp.Ez,center=mp.Vector3(.06,.13,0))
    sim=mp.Simulation(cell_size=cell,geometry=geo,boundary_layers=[mp.PML(pml)],sources=[src],resolution=res,dimensions=3)
    def box(gap):
        dims=[a+2*gap for a in full]
        mon=[]
        for axis in range(3):
            for sign in [-1,1]:
                center=[0.,0.,0.];center[axis]=sign*dims[axis]/2
                size=dims[:];size[axis]=0.
                mon.append((sign,sim.add_flux(f0,.30,5,mp.FluxRegion(center=mp.Vector3(*center),size=mp.Vector3(*size),direction=(mp.X,mp.Y,mp.Z)[axis]))))
        return mon
    a,b=box(.13),box(.27)
    sim.run(until_after_sources=after)
    def get(mon):
        faces=[[s*x for x in mp.get_fluxes(m)] for s,m in mon]
        return [sum(v) for v in zip(*faces)],faces
    aa,fa=get(a);bb,fb=get(b)
    freq=mp.get_flux_freqs(a[0][1])
    err=[abs(x-y)/max(abs(x),abs(y),1e-30) for x,y in zip(aa,bb)]
    sim.reset_meep()
    return dict(resolution=res,pml=pml,clearance=clearance,after=after,frequency=freq,inner=aa,outer=bb,inner_faces=fa,outer_faces=fb,relative_shell_flux_error=err)
rows=[]
for args in [(12,.65,.43,55),(18,.65,.43,70),(18,.85,.55,85)]:
    rows.append(run(*args))
    with open("evidence/result.json","w") as f: json.dump(dict(scope="generic open lossless PEC plate radiator, not QCL",meep=mp.__version__,rows=rows),f,indent=2)
print(json.dumps(rows,indent=2))
# Scope: shell conservation only, not field convergence or gain.
assert all(min(r["inner"])>0 and min(r["outer"])>0 for r in rows)
assert max(rows[-1]["relative_shell_flux_error"])<.08
