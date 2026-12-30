import numpy as np
# ---------- SDF primitives (p: (N,3)) ----------
def _len(v):return np.sqrt((v*v).sum(-1))
def sd_box(p,c,b,r=0.0):
    q=np.abs(p-c)-(np.asarray(b)-r);return _len(np.maximum(q,0))+np.minimum(q.max(-1),0)-r
def sd_sphere(p,c,r):return _len(p-c)-r
def sd_torus(p,c,R,r,axis='z'):
    q=p-c
    if axis=='z':a,b,h=q[:,0],q[:,1],q[:,2]
    elif axis=='y':a,b,h=q[:,0],q[:,2],q[:,1]
    else:a,b,h=q[:,1],q[:,2],q[:,0]
    return np.sqrt((np.sqrt(a*a+b*b)-R)**2+h*h)-r
def sd_cyl(p,a,b,r):  # capped cylinder segment a->b
    a=np.asarray(a,float);b=np.asarray(b,float);ba=b-a;pa=p-a
    baba=ba@ba;paba=pa@ba
    x=_len(pa*baba-np.outer(paba,ba))-r*baba;y=np.abs(paba-baba*0.5)-baba*0.5
    x2=x*x;y2=y*y*baba
    d=np.where(np.maximum(x,y)<0,-np.minimum(x2,y2),np.where(x>0,x2,0)+np.where(y>0,y2,0))
    return np.sign(d)*np.sqrt(np.abs(d))/baba
def sd_capsule(p,a,b,r):
    a=np.asarray(a,float);b=np.asarray(b,float);pa=p-a;ba=b-a
    h=np.clip((pa@ba)/(ba@ba),0,1);return _len(pa-np.outer(h,ba))-r
def sd_plane(p,h):return p[:,2]-h
# ---------- scene ----------
class Obj:
    def __init__(s,f,mat,bb=None):s.f=f;s.mat=mat;s.bb=bb
class Scene:
    def __init__(s):s.objs=[];s.beams=[];s.glows=[]
    def add(s,f,mat,bb=None):s.objs.append(Obj(f,mat,bb));return s
    def beam(s,pts,col,w=0.004):s.beams.append((np.array(pts,float),np.array(col),w))
    def sdf(s,p,need_id=False):
        d=np.full(len(p),1e9);idx=np.zeros(len(p),int)
        for k,o in enumerate(s.objs):
            if o.bb is not None:
                lo,hi=o.bb;m=np.all((p>lo-0.02)&(p<hi+0.02),1)
                dk=np.full(len(p),1e9)
                # outside bbox: distance to bbox as conservative bound
                q=np.maximum(lo-p,0)+np.maximum(p-hi,0);dk=_len(q)+0.01
                if m.any():dk[m]=o.f(p[m])
            else:dk=o.f(p)
            if need_id:
                w=dk<d;idx[w]=k
            d=np.minimum(d,dk)
        return (d,idx) if need_id else d
# ---------- materials ----------
M={
 'gold':dict(c=(0.95,0.66,0.26),spec=0.9,rough=0.25,metal=1),
 'copper':dict(c=(0.90,0.48,0.28),spec=0.8,rough=0.3,metal=1),
 'cuwire':dict(c=(0.85,0.42,0.22),spec=0.7,rough=0.35,metal=1,stripe=1),
 'alu':dict(c=(0.80,0.82,0.85),spec=0.6,rough=0.35,metal=1),
 'steel':dict(c=(0.62,0.64,0.67),spec=0.7,rough=0.25,metal=1),
 'darkalu':dict(c=(0.18,0.19,0.21),spec=0.3,rough=0.5,metal=0),
 'black':dict(c=(0.04,0.04,0.045),spec=0.25,rough=0.4,metal=0),
 'table':dict(c=(0.26,0.27,0.29),spec=0.35,rough=0.5,metal=0,holes=1),
 'si':dict(c=(0.13,0.14,0.22),spec=0.9,rough=0.12,metal=0,chip=1),
 'sin':dict(c=(0.30,0.20,0.42),spec=0.8,rough=0.15,metal=0),
 'pcb':dict(c=(0.06,0.20,0.10),spec=0.4,rough=0.3,metal=0),
 'pcbb':dict(c=(0.05,0.05,0.07),spec=0.4,rough=0.3,metal=0),
 'white':dict(c=(0.85,0.85,0.83),spec=0.2,rough=0.6,metal=0),
 'ceramic':dict(c=(0.92,0.90,0.85),spec=0.15,rough=0.6,metal=0),
 'blue':dict(c=(0.10,0.25,0.55),spec=0.4,rough=0.4,metal=0),
 'red':dict(c=(0.60,0.08,0.06),spec=0.4,rough=0.4,metal=0),
 'teflon':dict(c=(0.93,0.93,0.92),spec=0.2,rough=0.6,metal=0),
 'glass':dict(c=(0.55,0.70,0.75),spec=1.0,rough=0.05,metal=0),
 'diamond':dict(c=(0.75,0.80,0.85),spec=1.0,rough=0.05,metal=0),
 'yellowfib':dict(c=(0.95,0.75,0.10),spec=0.3,rough=0.5,metal=0),
 'bluefib':dict(c=(0.10,0.35,0.85),spec=0.3,rough=0.5,metal=0),
 'sapph':dict(c=(0.62,0.72,0.86),spec=0.9,rough=0.1,metal=0),
 'film':dict(c=(0.70,0.72,0.75),spec=0.9,rough=0.1,metal=1),
}
def normal(S,p,e=4e-4):
    ex=np.array([e,0,0]);ey=np.array([0,e,0]);ez=np.array([0,0,e])
    n=np.stack([S.sdf(p+ex)-S.sdf(p-ex),S.sdf(p+ey)-S.sdf(p-ey),S.sdf(p+ez)-S.sdf(p-ez)],1)
    return n/(_len(n)[:,None]+1e-12)
def march(S,o,d,tmax=12,steps=160,eps=3e-4):
    t=np.zeros(len(d));hit=np.zeros(len(d),bool);act=np.ones(len(d),bool)
    for _ in range(steps):
        ia=np.nonzero(act)[0]
        if len(ia)==0:break
        p=o[ia]+d[ia]*t[ia,None];dd=S.sdf(p)
        h=dd<eps*(1+t[ia]);hit[ia[h]]=True
        t[ia]+=np.maximum(dd*0.9,eps*0.5)
        far=t[ia]>tmax;act[ia[h|far]]=False
    return t,hit
def shadow(S,p,L,k=10,steps=48):
    res=np.ones(len(p));t=np.full(len(p),0.004);act=np.ones(len(p),bool)
    for _ in range(steps):
        ia=np.nonzero(act)[0]
        if len(ia)==0:break
        dd=S.sdf(p[ia]+L*t[ia,None])
        res[ia]=np.minimum(res[ia],k*dd/t[ia])
        t[ia]+=np.clip(dd,0.003,0.15)
        stop=(dd<1e-4)|(t[ia]>4);act[ia[stop]]=False
    return np.clip(res,0,1)
def ao(S,p,n):
    occ=np.zeros(len(p));sc=1.0
    for i in range(1,6):
        h=0.012*i;dd=S.sdf(p+n*h);occ+=(h-dd)*sc;sc*=0.6
    return np.clip(1-3.5*occ,0,1)
def env(d,top=(0.95,0.96,0.98),bot=(0.10,0.10,0.11)):
    z=d[:,2];t=np.clip(z*0.5+0.5,0,1)[:,None];top=np.array(top);bot=np.array(bot)
    c=bot*(1-t)**1.5+top*t**1.2
    ang=np.arctan2(d[:,1],d[:,0])
    band=(np.abs(z-0.12)<0.10)*(0.35+0.25*np.sin(ang*7)**8)
    c=c*(1-0.5*(np.abs(z)<0.25)[:,None])+band[:,None]*np.array([0.9,0.9,0.95])
    # softbox highlights
    for L,s in [((0.4,-0.5,0.77),1.6),((-0.6,-0.2,0.77),0.9)]:
        L=np.array(L)/np.linalg.norm(L);c=c+s*np.clip(d@L-0.93,0,1)[:,None]*12
    return c
def look(eye,tgt,W,H,fov=35):
    eye=np.array(eye,float);tgt=np.array(tgt,float);f=tgt-eye;f/=np.linalg.norm(f)
    r=np.cross(f,[0,0,1]);r/=np.linalg.norm(r);u=np.cross(r,f)
    a=np.tan(np.radians(fov)/2);ys,xs=np.mgrid[0:H,0:W]
    x=(2*(xs+0.5)/W-1)*a*W/H;y=(1-2*(ys+0.5)/H)*a
    d=f+x[...,None]*r+y[...,None]*u;d=d.reshape(-1,3);d/=_len(d)[:,None]
    return eye,d,(f,r,u,a)
def texd(m,p):
    M['_tmp']=m;return tex('_tmp',p,None)
def tex(name,p,base):
    m=M[name];c=np.tile(np.array(m['c']),(len(p),1))
    if m.get('stripe'):c*= (0.8+0.2*np.sin(p[:,2]*900))[:,None]**1 if False else (0.82+0.18*np.abs(np.sin((p[:,0]+p[:,1]+p[:,2])*1400)))[:,None]
    if m.get('holes'):
        g=0.025;fx=np.abs(((p[:,0]/g)%1)-0.5);fy=np.abs(((p[:,1]/g)%1)-0.5)
        rr=np.sqrt(fx**2+fy**2);c*=(0.3+0.7*np.clip((rr-0.10)/0.05,0,1))[:,None]
    if 'img' in m:
        T=m['img'];(x0,y0),(x1,y1)=m['ext'];h,w,_=T.shape
        u=np.clip(((p[:,0]-x0)/(x1-x0)*w).astype(int),0,w-1);v=np.clip(((y1-p[:,1])/(y1-y0)*h).astype(int),0,h-1)
        top=p[:,2]>m.get('ztop',-9)
        c=np.where(top[:,None],T[v,u],c)
    if m.get('chip'):
        c*=(0.92+0.08*np.sin(p[:,0]*700)*np.sin(p[:,1]*700))[:,None]
    return c
def render(S,eye,tgt,W=1200,H=800,fov=35,key=(0.5,-0.6,0.9),bg=None,ss=1,expo=1.0,glowscale=1.0,dof=1.2):
    WW,HH=W*ss,H*ss
    o,d,cam=look(eye,tgt,WW,HH,fov);O=np.tile(o,(len(d),1))
    t,hit=march(S,O,d)
    col=env(d)*0.55 if bg is None else np.tile(np.array(bg),(len(d),1))
    if bg is None:
        v=np.clip(d[:,2]*0.5+0.5,0,1);col=np.stack([0.06+0.16*v,0.065+0.17*v,0.075+0.19*v],1)
    ih=np.nonzero(hit)[0];p=O[ih]+d[ih]*t[ih,None]
    dd,idx=S.sdf(p,True);n=normal(S,p)
    L=np.array(key,float);L/=np.linalg.norm(L);L2=np.array([-0.7,0.3,0.5]);L2/=np.linalg.norm(L2)
    sh=shadow(S,p+n*0.002,L);oc=ao(S,p,n)
    out=np.zeros((len(p),3))
    for k,obj in enumerate(S.objs):
        m=idx==k
        if not m.any():continue
        mat=M[obj.mat] if isinstance(obj.mat,str) else obj.mat
        name=obj.mat if isinstance(obj.mat,str) else None
        base=tex(name,p[m],None) if name else (texd(mat,p[m]))
        nn=n[m];vv=-d[ih][m]
        dif=np.clip(nn@L,0,1)*sh[m];dif2=np.clip(nn@L2,0,1)*0.35
        r=vv-2*0*nn;refl=2*(nn*vv).sum(1)[:,None]*nn-vv
        hv=(L+vv);hv/=_len(hv)[:,None];sp=np.clip((nn*hv).sum(1),0,1)**(2/(mat['rough']**2+1e-3))*sh[m]
        e=env(refl);fres=0.04+0.96*(1-np.clip((nn*vv).sum(1),0,1))**5
        if mat['metal']:
            c=base*(0.10*oc[m,None]+0.35*dif[:,None]+0.12*dif2[:,None])+base*e*0.95*mat['spec']+sp[:,None]*mat['spec']*(0.4+base)*1.6
        else:
            c=base*(0.22*oc[m,None]+0.85*dif[:,None]+dif2[:,None])+(e*0.35*mat['spec']*fres[:,None])+sp[:,None]*mat['spec']*0.6
        if 'emit' in mat:c=c+np.array(mat['emit'])
        out[m]=c*oc[m,None]**0.5
    col[ih]=out
    img=col.reshape(HH,WW,3)
    depth=np.where(hit,t,20.0).reshape(HH,WW)
    # beams (laser lines) projected as glows
    f,r,u,a=cam
    if S.beams:
        ys,xs=np.mgrid[0:HH,0:WW]
        for pts,c,w in S.beams:
            for A,B in zip(pts,pts[1:]):
                def proj(P):
                    v=P-o;z=v@f;return np.array([(v@r)/z/a*HH/WW*0.5*WW/ (HH/WW) /1 ,0]) if False else ((v@r)/(z*a*WW/HH)*0.5*WW+WW/2, HH/2-(v@u)/(z*a)*0.5*HH, z)
                (x0,y0,z0),(x1,y1,z1)=proj(A),proj(B)
                seg=np.array([x1-x0,y1-y0]);l2=seg@seg+1e-9
                tt=np.clip(((xs-x0)*seg[0]+(ys-y0)*seg[1])/l2,0,1)
                dist=np.hypot(xs-(x0+tt*seg[0]),ys-(y0+tt*seg[1]))
                zz=z0+(z1-z0)*tt;wp=w*HH/(zz*a)*0.5
                g=np.exp(-(dist/np.maximum(wp,0.6))**2)*0.9+np.exp(-(dist/(wp*5+2))**2)*0.25
                img+=g[...,None]*c[None,None,:]*glowscale
    for (P,c,rad) in S.glows:
        ys,xs=np.mgrid[0:HH,0:WW];v=np.array(P)-o;z=v@f
        x0=(v@r)/(z*a*WW/HH)*0.5*WW+WW/2;y0=HH/2-(v@u)/(z*a)*0.5*HH
        rp=rad*HH/(z*a)*0.5;dist=np.hypot(xs-x0,ys-y0)
        img+=(np.exp(-(dist/rp)**2)+0.3*np.exp(-(dist/(3*rp))**2))[...,None]*np.array(c)[None,None,:]
    img=img*expo;img=img/(1+img*0.45)*1.3  # tonemap
    img=np.clip(img,0,1)**(1/1.9)
    if dof:
        from scipy.ndimage import gaussian_filter
        fd=np.linalg.norm(np.array(tgt,float)-np.array(eye,float))
        coc=np.clip(np.abs(depth-fd)/fd*dof*HH/100,0,6)
        levels=[0,1.5,3,6];stack=[img]+[np.stack([gaussian_filter(img[...,c],s) for c in range(3)],-1) for s in levels[1:]]
        out=np.zeros_like(img)
        for k in range(len(levels)-1):
            a,b=levels[k],levels[k+1];w=np.clip((coc-a)/(b-a),0,1)[...,None];sel=((coc>=a)&(coc<b))[...,None] if k<len(levels)-2 else (coc>=a)[...,None]
            out=np.where(sel,stack[k]*(1-w)+stack[k+1]*w,out)
        img=out
    if ss>1:img=img.reshape(H,ss,W,ss,3).mean((1,3))
    # vignette
    yy,xx=np.mgrid[0:H,0:W];vg=1-0.28*(((xx-W/2)/(W/2))**2+((yy-H/2)/(H/2))**2)
    img=img*vg[...,None]
    return np.clip(img,0,1)

def project(P,eye,tgt,W,H,fov=35):
    eye=np.array(eye,float);tgt=np.array(tgt,float);f=tgt-eye;f/=np.linalg.norm(f)
    r=np.cross(f,[0,0,1]);r/=np.linalg.norm(r);u=np.cross(r,f);a=np.tan(np.radians(fov)/2)
    v=np.array(P,float)-eye;z=v@f
    return ((v@r)/(z*a*W/H)*0.5*W+W/2, H/2-(v@u)/(z*a)*0.5*H)
