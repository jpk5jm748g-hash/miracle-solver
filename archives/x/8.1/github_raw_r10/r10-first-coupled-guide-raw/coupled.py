import meep as mp, numpy as np, json, os
mp.verbosity(0)
rows=[]
# Generic lossless nondispersive dielectric pair, units arbitrary.
# Invariance along x; finite transverse periodic eigenmode box.
for res,ap,gap,f in [(20,1.5,.16,1.35),(32,1.5,.16,1.35),(40,1.5,.16,1.35),(32,2.,.16,1.35),(32,1.5,.10,1.35),(32,1.5,.24,1.35),(32,1.5,.16,1.30),(32,1.5,.16,1.40)]:
    w=.42;h=.30;d=(w+gap)/2
    geom=[mp.Block(size=mp.Vector3(mp.inf,w,h),center=mp.Vector3(0,s*d,0),material=mp.Medium(index=2.0)) for s in [-1,1]]
    sim=mp.Simulation(cell_size=mp.Vector3(.6,2*ap,2*ap),geometry=geom,resolution=res)
    sim.init_sim()
    vals=[]
    where=mp.Volume(center=mp.Vector3(),size=mp.Vector3(0,2*ap,2*ap))
    for par in [mp.ODD_Y+mp.EVEN_Z,mp.EVEN_Y+mp.EVEN_Z]:
        mode=sim.get_eigenmode(f,mp.X,where,1,mp.Vector3(1.6*f,0,0),match_frequency=True,parity=par,resolution=2*res)
        vals.append(dict(k=float(mode.k.x),kdom=float(mode.kdom.x),freq=float(mode.freq),vg=float(mode.group_velocity)))
    dk=abs(vals[0]['k']-vals[1]['k'])
    row=dict(res=res,aperture=ap,gap=gap,f=f,mode=vals,delta_k=dk,beat_transfer_length=1/(2*dk))
    print('ROW '+json.dumps(row),flush=True);rows.append(row)
    assert dk>0 and all(f<v['k']<2*f and v['vg']>0 and abs(v['freq']-f)<1e-5 for v in vals)
    sim.reset_meep()
out=dict(solver=mp.__version__,commit=os.environ['GITHUB_SHA'],rows=rows)
with open('evidence/coupled.json','w') as h:json.dump(out,h,indent=2)
print('RESULT_JSON '+json.dumps(out))
