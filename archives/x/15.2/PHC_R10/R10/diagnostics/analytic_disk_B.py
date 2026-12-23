import grcwa, numpy as np, scipy.special as sp, json, sys, platform, importlib.metadata as im
from grcwa.rcwa import MakeKPMatrix, SolveLayerEigensystem
from numpy.polynomial.legendre import leggauss
print(sys.version,platform.platform(),im.version('grcwa'),np.__version__,flush=True)
lam=520.9; nw=1.333; epau=-3.946161+2.58044j
def run(p,d,ng,analytic):
    h=4.; obj=grcwa.obj(ng,[p,0],[0,p],1/lam,0.,0.,verbose=0)
    obj.Add_LayerUniform(0,nw**2)
    obj.Add_LayerGrid(h,512,512)
    obj.Add_LayerUniform(80,2.45**2)
    obj.Add_LayerUniform(200,(1.9+0.005j)**2)
    obj.Add_LayerUniform(0,1.52**2)
    obj.Init_Setup()
    obj.MakeExcitationPlanewave(0,0,1,0,order=0)
    # Centered disk Fourier coefficients, no pixel integration.
    G=np.asarray(obj.G)
    dg=G[:,None,:]-G[None,:,:]
    u=2*np.pi*(d/2)/p*np.linalg.norm(dg,axis=2)
    fac=np.ones_like(u)
    nz=u>0; fac[nz]=2*sp.j1(u[nz])/u[nz]
    C=(np.pi*d*d/(4*p*p))*fac*(-1.0)**(dg[:,:,0]+dg[:,:,1])
    if analytic:
        ep=nw**2*np.eye(obj.nG)+(epau-nw**2)*C
        epinv=np.linalg.inv(ep)
        ep2=np.block([[ep,np.zeros_like(ep)],[np.zeros_like(ep),ep]])
        idx=obj.id_list[1]
        obj.Patterned_epinv_list[idx[2]]=epinv
        obj.Patterned_ep2_list[idx[2]]=ep2
        kp=MakeKPMatrix(obj.omega,1,epinv,obj.kx,obj.ky)
        obj.kp_list[idx[1]]=kp
        q,phi=SolveLayerEigensystem(obj.omega,obj.kx,obj.ky,kp,ep2)
        obj.q_list[idx[1]]=q; obj.phi_list[idx[1]]=phi
    else:
        # Same origin as analytic disk.
        x=(np.arange(512)+.5)*p/512-p/2
        X,Y=np.meshgrid(x,x,indexing='ij')
        obj.GridLayer_geteps(np.where(X*X+Y*Y<=(d/2)**2,epau,nw**2+0j).ravel())
    R,T=map(float,np.real(obj.RT_Solve(normalize=1)))
    def flux(layer,z):
        E,H=obj.Solve_FieldFourier(layer,z)
        return float(np.real(np.vdot(H[1],E[0])-np.vdot(H[0],E[1])))
    inc=flux(0,0)/(1-R)
    aa=(flux(1,0)-flux(1,h))/inc
    af=(flux(3,0)-flux(3,200))/inc
    row=dict(p=p,d=d,nG=int(obj.nG),analytic=analytic,R=R,T=T,Aau=aa,Afto=af,closure=abs(1-R-T-aa-af))
    if analytic and ng<=121:
        def integral(n):
            nodes,weights=leggauss(n)
            s=0.
            for z,w in zip((nodes+1)*h/2,weights*h/2):
                E,H=obj.Solve_FieldFourier(1,z)
                s+=w*sum(float(np.real(np.vdot(v,C@v))) for v in E)
            return float(2*np.pi/lam*epau.imag*s/inc)
        row['volume_loss_12']=integral(12)
        row['volume_loss_24']=integral(24)
        row['volume_flux_difference']=abs(row['volume_loss_24']-aa)
    assert min(R,T,aa,af)>-1e-7 and row['closure']<2e-6
    print('RESULT',json.dumps(row,sort_keys=True),flush=True)
    return row
rows=[]
# Recover the previously incomplete second reference, avoid repeated high-order quadratures.
for n in (121,225,361):
    rows.append(run(15,9,n,True))
    with open('analytic_results.json','w') as f: json.dump(rows,f,indent=2)
print('PASS: exact shape coefficients in finite Laurent basis; numerical field/volume audit only.')
