"""Volume shape derivative vs one-sided boundary stress: diagonal width perturbation.
Closed PEC outer box and R03 Q1 magnetic formulation, not an open-mode certificate.
"""
import pathlib
P=pathlib.Path(__file__).resolve().parents[1]
exec(compile((P/'code'/'dielectric_r03.py').read_text().split('# Use a fixed elastic p=18 basis')[0],str(P/'code'/'dielectric_r03.py'),'exec'))

def vfun(x,air,power):
    a=W/2; t=np.clip((abs(x)-a)/air,0,1); v=np.where(abs(x)<=a,x/a,np.sign(x)*(1-t)**power); dv=np.where(abs(x)<=a,1/a,-power*(1-t)**(power-1)/air);return v,dv

def deform(g,t,air):
    gg=g.copy(); x=g['x']+t*vfun(g['x'],air,1)[0]; i=g['i'];gg['x']=x;gg['hx']=x[i+1]-x[i];gg['xm']=(x[i+1]+x[i])/2;return gg

def diag(g,ss,air):
    gp,gw=leggauss(4); norms=0.; hvnorm=0.; vols=np.zeros(2); traces=np.zeros(2); mode=0
    nodal=ss['full'][:,0].reshape(3,g['nn'])[:,g['nodes']]; er=g['er'];
    for s,ws in zip(gp,gw):
      for t,wt in zip(gp,gw):
        x=g['xm']+s*g['hx']/2; z=g['zm']+t*g['hz']/2; w=ws*wt*g['hx']*g['hz']/4*(R+x)/R
        F,Dx,Dz=shapes(s,t,g['hx'],g['hz']); Hraw=np.einsum('cni,ni->cn',nodal,F); Hsq=abs(Hraw)**2; E,_=ss['field'](x,z); Esq=er*abs(E)**2
        norms+=np.sum(w*Esq.sum(axis=0));hvnorm+=np.sum(w*Hsq.sum(axis=0))
        for k,power in enumerate((1,2)):
            v,dv=vfun(x,air,power); a=np.vstack([dv,v/(R+x),np.zeros_like(x)]); B=2*a-a.sum(axis=0)
            # half normalized frequency derivative; use unnormalized H mass=1, E norm=1
            vols[k]+=np.sum(w*np.sum(B*(Esq+Hsq),axis=0))/2
    for sign in (-1,1):
      zz=g['z']; j=np.where(abs((zz[:-1]+zz[1:])/2)<H/2)[0];mid=(zz[j+1]+zz[j])/2;dw=zz[j+1]-zz[j]
      for s,ws in zip(gp,gw):
        z=mid+s*dw/2;x=np.full_like(z,sign*W/2);w=ws*dw/2*(R+x)/R
        for k,d in enumerate((-1,1)):
            E,eps=ss['field'](x,z,(d*sign,0)); stress=(n*n-1)*np.sum(abs(E[[1,2]])**2,axis=0)-(1/(n*n)-1)*eps**2*abs(E[0])**2
            traces[k]-=np.sum(w*stress)/2
    return vols,traces,norms,hvnorm
rows=[]; air=1.5
for step in (.2,.1,.075,.05):
    g=grid(air,step); ss=fem(g,17000); v,tr,ne,nh=diag(g,ss,air)
    eps=0.002 # um width of one side; total core width changes by 2eps
    fd=(fem(deform(g,eps,air),17000)['freq'][0]-fem(deform(g,-eps,air),17000)['freq'][0])/(2*eps*ss['freq'][0])
    row=dict(step_um=step,ndof=ss['ndof'],freq_Hz=float(ss['freq'][0]),volume_per_um=v.tolist(),surface_per_um=tr.tolist(),finite_difference_per_um=float(fd),surface_gap_relative=float(abs(tr[0]-tr[1])/abs(fd)),volume_extension_gap_relative=float(abs(v[0]-v[1])/abs(fd)),volume_fd_relative=float(max(abs(v-fd))/abs(fd)),electric_norm=float(ne),magnetic_norm=float(nh),divergence_fraction=float(ss['dis'][0]))
    rows.append(row); print(row,flush=True); (P/'data'/'r04_shape.json').write_text(json.dumps(rows,indent=2))
