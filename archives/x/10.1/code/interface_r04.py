"""Mixed Maxwell stress volume identity, two extensions of the same mechanical eigenvector.
The continuum identity is exact for Maxwell fields. Computed fields are finite PEC Q1 penalty modes.
"""
import pathlib
P=pathlib.Path(__file__).resolve().parents[1]
exec(compile((P/'code'/'dielectric_r03.py').read_text().split('# Use a fixed elastic p=18 basis')[0],str(P/'code'/'dielectric_r03.py'),'exec'))
ms=17000;mp=-16999;q=33999;p=22;air=1.5
A=assembly(p,p+9); vals,U=eigh(A['K'],A['M']); f=afac*np.sqrt(vals); ns=(p+1)**2

def gradV(x,z,uv,power):
    X=np.clip(x,-W/2,W/2);Z=np.clip(z,-H/2,H/2)
    tx=np.maximum(abs(x)-W/2,0)/air;tz=np.maximum(abs(z)-H/2,0)/air
    ax=np.maximum(1-tx,0)**power;az=np.maximum(1-tz,0)**power
    dax=np.where(tx>0,-power*np.maximum(1-tx,0)**(power-1)*np.sign(x)/air,0);daz=np.where(tz>0,-power*np.maximum(1-tz,0)**(power-1)*np.sign(z)/air,0)
    B,DX=basis(p,X,W/2);C,DZ=basis(p,Z,H/2)
    def value(b,c):return np.einsum('ni,kij,nj->nk',b,uv.reshape(3,p+1,p+1),c,optimize=True)
    v0=value(B,C);vr=value(DX,C)*(abs(x)<W/2)[:,None];vz=value(B,DZ)*(abs(z)<H/2)[:,None]
    v=v0*(ax*az)[:,None];dr=vr*(ax*az)[:,None]+v0*(dax*az)[:,None];dz=vz*(ax*az)[:,None]+v0*(ax*daz)[:,None]; dp=1j*q*v;dp[:,0]-=v[:,1];dp[:,1]+=v[:,0];dp/=(R+x)[:,None]
    return v,np.stack([dr,dp,dz],axis=2)

def volume(g,ss,pp,uv):
    gp,gw=leggauss(4); out=np.zeros(2,complex); curlterm=out.copy(); er=g['er'];
    sh=ss['full'][:,0].reshape(3,g['nn'])[:,g['nodes']];ph=pp['full'][:,0].reshape(3,g['nn'])[:,g['nodes']]; kk=(pp['freq'][0]-ss['freq'][0])*2*np.pi/(c*1e6)
    # Align H normalization and E normalization. Negative optical order is (E*, -H*).
    for s,ws in zip(gp,gw):
      for t,wt in zip(gp,gw):
        x=g['xm']+s*g['hx']/2;z=g['zm']+t*g['hz']/2;w=ws*wt*g['hx']*g['hz']/4*(R+x)/R
        F,_,_=shapes(s,t,g['hx'],g['hz']);hs=np.einsum('cni,ni->nc',sh,F).astype(complex);hp=np.einsum('cni,ni->nc',ph,F).astype(complex);hs[:,1]*=1j;hp[:,1]*=1j;hs=hs.conj()/np.sqrt(1-ss['dis'][0]);hp=-hp.conj()/np.sqrt(1-pp['dis'][0]);es=ss['field'](x,z)[0].T.conj();ep=pp['field'](x,z,negative=True)[0].T
        def T(a,b):
            ab=np.einsum('ni,nj->nij',a,b);return ab+ab.transpose(0,2,1)-np.eye(3)[None,:,:]*np.sum(a*b,axis=1)[:,None,None]
        stress=er[:,None,None]*T(es,ep)+T(hs,hp);div=1j*kk*er[:,None]*(np.cross(hs,ep)-np.cross(es,hp))
        for k,power in enumerate((1,2)):
            v,dv=gradV(x,z,uv,power);out[k]-=np.sum(w*np.einsum('nij,nij->n',stress,dv));curlterm[k]-=np.sum(w*np.sum(div*v,axis=1))
    return out,curlterm
rows=[];idx=None
for step in (.1,.075,.05):
    g=grid(air,step);ss=fem(g,ms);pp=fem(g,abs(mp));beat=ss['freq'][0]-pp['freq'][0];PE,MBc,MBa,trerr=drive_optical(g,ss,pp,p)
    if idx is None:
        zp=np.sqrt(hb/(2*2*np.pi*f*rho*volume_factor)); gg=abs(np.sqrt(ss['freq'][0]*pp['freq'][0])/2*1e6*zp*((PE-(MBc+MBa)/2)@U)); gam=1e12/rho*np.real(np.einsum('ij,ij->j',U.conj(),A['Kv']@U))/(2*np.pi);idx=int(np.argmax(gg**2*gam/((f-beat)**2+(gam/2)**2)))
    uv=U[:,idx]; vb,div=volume(g,ss,pp,uv);surf=np.array([MBc@uv,MBa@uv]); total=vb+div; # absolute/relative sign meaningful for same numerical phase
    conv=np.sqrt(ss['freq'][0]*pp['freq'][0])/2*1e6*np.sqrt(hb/(2*2*np.pi*f[idx]*rho*volume_factor))
    row=dict(step_um=step,ndof=ss['ndof'],mode=idx,acoustic_Hz=float(f[idx]),beat_Hz=float(beat),trace_relative=trerr,PE_Hz=float(abs(PE@uv)*conv),surface_MB_Hz=(abs(surf)*conv).tolist(),volume_MB_Hz=(abs(total)*conv).tolist(),frequency_correction_Hz=(abs(div)*conv).tolist(),surface_difference_Hz=float(abs(surf[0]-surf[1])*conv),extension_difference_Hz=float(abs(total[0]-total[1])*conv),volume_surface_mean_difference_Hz=float(abs(total.mean()-surf.mean())*conv),volume_combined_g0_Hz=(abs(PE@uv-total)*conv).tolist())
    rows.append(row);print(row,flush=True);(P/'data'/'r04_interface.json').write_text(json.dumps(rows,indent=2))
