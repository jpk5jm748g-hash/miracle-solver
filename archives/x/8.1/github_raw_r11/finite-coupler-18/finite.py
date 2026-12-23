import meep as mp,numpy as np,json,os
mp.verbosity(0)
# Generic nondispersive dielectric reference, not a material-specific design.
res=int(os.environ['RES']);w=.42;h=.30;gap=.10;y0=.9;d=(w+gap)/2
L=16.23;lt=2.5;dp=.65;f=1.35
edge=L/2+lt;xp=edge+1.0;xs=-edge-2.0
sx=2*(edge+2.8+dp);sy=4.4;sz=2.5;par=mp.EVEN_Z
mat=mp.Medium(index=2.)
def prism(sign):
    xx=np.r_[-sx/2,-edge,np.linspace(-edge,-L/2,21)[1:],L/2,np.linspace(L/2,edge,21)[1:],sx/2]
    u=np.clip((np.abs(xx)-L/2)/lt,0,1);yc=sign*(d+(y0-d)*(.5-.5*np.cos(np.pi*u)))
    verts=[mp.Vector3(float(x),float(y-w/2),-h/2) for x,y in zip(xx,yc)]
    verts += [mp.Vector3(float(x),float(y+w/2),-h/2) for x,y in zip(xx[::-1],yc[::-1])]
    return mp.Prism(verts,height=h,axis=mp.Vector3(0,0,1),material=mat)
result={};inc=None;data=None
for device in [False,True]:
    geom=[prism(-1),prism(1)] if device else [mp.Block(size=mp.Vector3(mp.inf,w,h),center=mp.Vector3(0,-y0,0),material=mat)]
    sim=mp.Simulation(cell_size=mp.Vector3(sx,sy,sz),geometry=geom,resolution=res,boundary_layers=[mp.PML(dp)],
      symmetries=[mp.Mirror(mp.Z,phase=1)],sources=[mp.EigenModeSource(src=mp.GaussianSource(f,fwidth=.20),center=mp.Vector3(xs,-y0,0),size=mp.Vector3(0,1.5,1.15),direction=mp.X,eig_band=1,eig_parity=par,eig_match_freq=True)])
    left=sim.add_flux(f,0,1,mp.FluxRegion(center=mp.Vector3(-xp,0,0),size=mp.Vector3(0,sy-2*dp,sz-2*dp)))
    right=sim.add_flux(f,0,1,mp.FluxRegion(center=mp.Vector3(xp,0,0),size=mp.Vector3(0,sy-2*dp,sz-2*dp)))
    ports=[sim.add_mode_monitor(f,0,1,mp.ModeRegion(center=mp.Vector3(xp,s*y0,0),size=mp.Vector3(0,1.5,1.15),direction=mp.X)) for s in [-1,1]]
    if device:sim.load_minus_flux_data(left,data)
    sim.run(until_after_sources=100)
    lf=float(mp.get_fluxes(left)[0]);rf=float(mp.get_fluxes(right)[0])
    mode=[]
    for mon in ports:
        coeff=sim.get_eigenmode_coefficients(mon,[1],eig_parity=par,direction=mp.NO_DIRECTION,kpoint_func=lambda ff,b:mp.Vector3(1.6*ff,0,0),eig_resolution=2*res)
        mode.append([float(x) for x in np.abs(coeff.alpha[0,0])**2])
    row=dict(device=device,left_flux=lf,right_flux=rf,mode_power=mode)
    print('ROW '+json.dumps(row),flush=True)
    if not device:
        data=sim.get_flux_data(left);inc=lf;result['reference']=row
    else:
        row['cross_mode_over_reference']=mode[1][0]/result['reference']['mode_power'][0][0]
        row['through_mode_over_reference']=mode[0][0]/result['reference']['mode_power'][0][0]
        row['reflected_flux_over_incident']=-lf/inc
        row['transmitted_flux_over_incident']=rf/inc
        row['flux_balance']=row['reflected_flux_over_incident']+row['transmitted_flux_over_incident']
        result['device']=row
    sim.reset_meep()
out=dict(solver=mp.__version__,commit=os.environ['GITHUB_SHA'],resolution=res,geometry=dict(L=L,transition=lt,width=w,height=h,gap=gap,index=2.,f=f),**result)
print('RESULT_JSON '+json.dumps(out),flush=True)
with open('evidence/finite.json','w') as outfp:json.dump(out,outfp,indent=2)
assert inc>0 and np.isfinite(out['device']['cross_mode_over_reference'])
