import grcwa,numpy as np,math,json,sys,platform,importlib.metadata as im
print(sys.version,platform.platform(),im.version('grcwa'),np.__version__)
# Generic public optical reference: no reactor, catalyst kinetics, or private manuscript.
# Au thin-film optical constant at 520.9 nm; illustrative dielectric layers.
lam=520.9; water=1.333; epau=-3.946161+2.58044j
def run(p,d,h,t,ng,nx):
    obj=grcwa.obj(ng,[p,0],[0,p],1/lam,0.,0.,verbose=0)
    obj.Add_LayerUniform(0,water**2)
    if d>0: obj.Add_LayerGrid(h,nx,nx)
    obj.Add_LayerUniform(t,2.45**2)
    obj.Add_LayerUniform(200,(1.9+0.005j)**2)
    obj.Add_LayerUniform(0,1.52**2)
    obj.Init_Setup()
    obj.MakeExcitationPlanewave(0,0,1,0,order=0)
    if d>0:
        coord=(np.arange(nx)+.5)*p/nx-p/2
        X,Y=np.meshgrid(coord,coord,indexing='ij')
        ep=np.where(X*X+Y*Y<=(d/2)**2,epau,water**2+0j)
        obj.GridLayer_geteps(ep.ravel())
    R,T=map(float,np.real(obj.RT_Solve(normalize=1)))
    # Parseval cell-averaged z flux from Fourier E,H at both interfaces.
    def flux(layer,z):
        E,H=obj.Solve_FieldFourier(layer,z)
        return float(np.real(np.vdot(H[1],E[0])-np.vdot(H[0],E[1])))
    incident=flux(0,0)/(1-R)
    fidx=3 if d>0 else 2
    Aau=(flux(1,0)-flux(1,h))/incident if d>0 else 0.
    Afto=(flux(fidx,0)-flux(fidx,200))/incident
    closure=abs(1-R-T-Aau-Afto)
    row=dict(p=p,d=d,h=h,t=t,nG=int(obj.nG),requested=ng,nx=nx,R=R,T=T,Aau=Aau,Afto=Afto,closure=closure)
    assert min(R,T,Aau,Afto)>-1e-7 and closure<2e-6
    print('RESULT',json.dumps(row,sort_keys=True),flush=True)
    return row
rows=[]
for ng,nx in [(25,96),(49,128),(81,192),(121,256)]:
    rows.append(run(20,6,4,80,ng,nx))
for t in (40,80,120):
    rows.append(run(20,0,4,t,25,96))
    for p in (15,20,30):
        for d in (6,9):
            rows.append(run(p,d,4,t,49,128))
# Recompute the largest numerical Au absorption on the finite scan.
best=max(rows,key=lambda r:r['Aau'])
for ng,nx in [(81,192),(121,256)]:
    rows.append(run(best['p'],best['d'],best['h'],best['t'],ng,nx))
with open('rcwa_results.json','w') as f: json.dump(rows,f,indent=2)
print('PASS: finite Fourier/pixel truncation; no continuum or chemistry certificate')
