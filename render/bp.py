import sys,json,numpy as np
from PIL import Image,ImageDraw
import scenes as SC
from rt import march,normal,Scene,_len
plan=json.load(open(sys.argv[2]));k=sys.argv[1];p=plan[k];PX=int(sys.argv[3]) if len(sys.argv)>3 else 640
args=[p['arg']] if p['arg'] else []
S,cam,lab=getattr(SC,p['arch'])(*args)
# drop infinite table / bbox-less planes
S2=Scene();S2.objs=[o for o in S.objs if not (o.bb is None and o.mat in('table',))]
lo=np.min([o.bb[0] for o in S2.objs if o.bb is not None],0);hi=np.max([o.bb[1] for o in S2.objs if o.bb is not None],0)
# robust extent: clip to the 2-98 percentile of bbox centres +- margin
C=np.array([(o.bb[0]+o.bb[1])/2 for o in S2.objs if o.bb is not None])
qlo=np.percentile(C,1,0);qhi=np.percentile(C,99,0)
lo=np.maximum(lo,qlo-0.6*(qhi-qlo+0.05));hi=np.minimum(hi,qhi+0.6*(qhi-qlo+0.05))
ctr=(lo+hi)/2;ext=(hi-lo)
class Cut:
    def __init__(s,S,yc):s.S=S;s.yc=yc;s.objs=S.objs
    def sdf(s,q,need_id=False):
        r=s.S.sdf(q,need_id)
        cut=s.yc-q[:,1]   # keep y>=yc
        if need_id:return np.maximum(r[0],cut),r[1]
        return np.maximum(r,cut)
def view(Sx,axis,sign,W,H,span):
    # orthographic: axis is view direction index, image axes u,v
    u,v={1:(0,2),2:(0,1),0:(1,2)}[axis]
    su,sv=span
    us=ctr[u]+(np.arange(W)+0.5-W/2)*su/W;vs=ctr[v]-(np.arange(H)+0.5-H/2)*sv/H
    UU,VV=np.meshgrid(us,vs);O=np.zeros((W*H,3));O[:,u]=UU.ravel();O[:,v]=VV.ravel()
    O[:,axis]=ctr[axis]-sign*(ext[axis]/2+1.0);d=np.zeros(3);d[axis]=sign;D=np.tile(d,(W*H,1))
    t,hit=march(Sx,O,D,tmax=ext[axis]+3,steps=220,eps=2e-4)
    idx=np.full(W*H,-1);n=np.zeros((W*H,3));ih=np.nonzero(hit)[0]
    P=O[ih]+D[ih]*t[ih,None]
    if len(ih):
        _,ii=Sx.sdf(P,True);idx[ih]=ii;n[ih]=normal(Sx,P)
    cutface=np.zeros(W*H,bool)
    if isinstance(Sx,Cut) and len(ih):cutface[ih]=np.abs(P[:,1]-Sx.yc)<3e-3
    return idx.reshape(H,W),np.where(hit,t,1e3).reshape(H,W),n.reshape(H,W,3),cutface.reshape(H,W),(u,v,su,sv)
def lines(idx,dep,n,cut,scale):
    H,W=idx.shape;E=np.zeros((H,W),bool)
    for a,b in [((slice(None),slice(1,None)),(slice(None),slice(None,-1))),((slice(1,None),slice(None)),(slice(None,-1),slice(None)))]:
        both=(idx[a]>=0)&(idx[b]>=0)
        e=(idx[a]!=idx[b])|(both&(np.abs(dep[a]-dep[b])>2.5*scale))|(both&((n[a]*n[b]).sum(-1)<0.82))|(cut[a]!=cut[b])
        E[a]|=e
    return E
BG=(14,44,92);FG=(232,240,255);HT=(150,185,235)
def draw(res,W,H):
    idx,dep,n,cut,(u,v,su,sv)=res
    E=lines(idx,dep,n,cut,su/W)
    img=np.zeros((H,W,3),np.uint8);img[:]=BG
    yy,xx=np.mgrid[0:H,0:W]
    g=((xx%40)==0)|((yy%40)==0);img[g]=(28,62,118)
    hat=cut&(((xx+yy)%9)==0);img[hat]=HT
    img[E]=FG
    Ei=Image.fromarray(img)
    return Ei
W=PX;H=int(PX*0.62)
span_f=(max(ext[0],ext[2]/0.62)*1.08,)*1;sf=span_f[0]
outs={}
# front (look +y), top (look -z), side (look -x), half-section front
res={'front':view(S2,1,1,W,H,(sf,sf*0.62)),
     'top':view(S2,2,-1,W,H,(max(ext[0],ext[1]/0.62)*1.08,max(ext[0],ext[1]/0.62)*1.08*0.62)),
     'side':view(S2,0,-1,W,H,(max(ext[1],ext[2]/0.62)*1.08,max(ext[1],ext[2]/0.62)*1.08*0.62)),
     'section':view(Cut(S2,ctr[1]),1,1,W,H,(sf,sf*0.62))}
meta={}
for nm,r in res.items():
    draw(r,W,H).save(f'bpout/{k}_{nm}.png')
    u,v,su,sv=r[4]
    L=[]
    for name,P in lab.items():
        P=np.array(P,float);x=(P[u]-ctr[u])/su*W+W/2;y=-(P[v]-ctr[v])/sv*H+H/2
        if 0<=x<W and 0<=y<H:L.append(dict(text=p['ren'].get(name,name),x=float(x)/W,y=float(y)/H))
    meta[nm]=L
# detail layout from chip texture if any object carries an image
det=None
for o in S.objs:
    if isinstance(o.mat,dict) and 'img' in o.mat:det=o.mat['img'];break
if det is not None:
    a=np.asarray(det,float)
    if a.max()>1.5:a=a/255.
    if a.ndim==2:a=np.stack([a]*3,-1)
    gr=a[...,:3].mean(-1);gy,gx=np.gradient(gr);e=np.hypot(gx,gy)
    e=e>np.percentile(e,90)*0.9+1e-3
    im=np.zeros(gr.shape+(3,),np.uint8);im[:]=BG;im[e]=FG
    Image.fromarray(im).resize((W,int(W*gr.shape[0]/gr.shape[1]))).save(f'bpout/{k}_detail.png');meta['detail']=True
json.dump(dict(meta=meta,parts=sorted(set(o.mat if isinstance(o.mat,str) else 'patterned chip' for o in S2.objs))),open(f'bpout/{k}.json','w'))
print(k,'ok')
