import meep as mp
import math,json
expected=math.hypot(1,1/.8)/2
rows=[]
for res in (60,80,100):
    cell=mp.Vector3(1.4,1.2,.9)
    geometry=[mp.Block(size=cell,material=mp.metal),
              mp.Block(size=mp.Vector3(1,.8,.5),material=mp.air)]
    src=mp.Source(mp.GaussianSource(expected,fwidth=.3),component=mp.Ez,center=mp.Vector3())
    sim=mp.Simulation(cell_size=cell,geometry=geometry,sources=[src],resolution=res,eps_averaging=False,symmetries=[mp.Mirror(mp.X,phase=1),mp.Mirror(mp.Y,phase=1),mp.Mirror(mp.Z,phase=-1)])
    h=mp.Harminv(mp.Ez,mp.Vector3(),expected,.3)
    sim.run(mp.after_sources(h),until_after_sources=60)
    mode=min(h.modes,key=lambda m:abs(m.freq-expected))
    rows.append(dict(resolution=res,frequency=mode.freq,expected=expected,relative_error=abs(mode.freq/expected-1),decay=mode.decay,amplitude=abs(mode.amp),harminv_error=abs(mode.err)))
    sim.reset_meep()
print(json.dumps(rows,indent=2))
with open('evidence/results.json','w') as f: json.dump(rows,f,indent=2)
assert rows[-1]['relative_error']<.05
