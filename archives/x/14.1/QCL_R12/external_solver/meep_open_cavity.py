"""Unexecuted specialist-solver input for a *passive PEC* 3D open ridge benchmark.
It deliberately excludes realistic metal impedance, caps, electrical port, carrier,
and gain. A successful run is not full device validation. Unit length=1 um.
"""
import argparse,json,meep as mp
p=argparse.ArgumentParser();p.add_argument('--width',type=float,default=14);p.add_argument('--length',type=float,default=250);p.add_argument('--height',type=float,default=7.12467);p.add_argument('--res',type=float,default=.75);p.add_argument('--air',type=float,default=30);p.add_argument('--time',type=float,default=4000);a=p.parse_args()
# y propagation, z growth, x ridge width. PML in all directions, ideal finite plates.
f0=4.080356846/299.792458;dpml=15.;mt=2./a.res # numerical PEC plate thickness, not physical Au thickness
sx=a.width+2*(a.air+dpml);sy=a.length+2*(a.air+dpml);sz=a.height+2*(a.air+dpml+mt)
geo=[mp.Block(center=mp.Vector3(),size=mp.Vector3(a.width,a.length,a.height),material=mp.Medium(index=3.6))]
for sg in [-1,1]:geo.append(mp.Block(center=mp.Vector3(0,0,sg*(a.height+mt)/2),size=mp.Vector3(a.width,a.length,mt),material=mp.metal))
srcpos=mp.Vector3(.19*a.width,.13*a.length,0);src=[mp.Source(mp.GaussianSource(frequency=f0,fwidth=.25*f0),component=mp.Ez,center=srcpos)]
sim=mp.Simulation(cell_size=mp.Vector3(sx,sy,sz),boundary_layers=[mp.PML(dpml)],geometry=geo,sources=src,resolution=a.res,dimensions=3,force_complex_fields=True)
h=mp.Harminv(mp.Ez,srcpos,f0,.25*f0);sim.run(mp.after_sources(h),until_after_sources=a.time)
rows=[dict(f_THz=float(m.freq*299.792458),decay_per_um=float(m.decay),Q=float(m.Q),error=float(m.err)) for m in h.modes]
if mp.am_master():
 print(json.dumps(dict(meep=mp.__version__,args=vars(a),scope='passive PEC numerical benchmark only',modes=rows),indent=2));open('meep_result.json','w').write(json.dumps(dict(meep=mp.__version__,args=vars(a),modes=rows),indent=2))
