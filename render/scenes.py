import numpy as np
from rt import *
from rt import _len
import tex as T
V=lambda *a:np.array(a,float)
def bb(c,h):c=np.array(c,float);h=np.array(h,float);return (c-h,c+h)
def table(S,h=0.0,mat='table'):S.add(lambda p:sd_plane(p,h),mat)
def boxo(S,c,h,mat,r=0.003):S.add(lambda p,c=V(*c),h=h:sd_box(p,c,h,r),mat,bb=bb(c,h))
def cyl(S,a,b,r,mat):
    a=V(*a);b=V(*b);lo=np.minimum(a,b)-r;hi=np.maximum(a,b)+r
    S.add(lambda p:sd_cyl(p,a,b,r),mat,bb=(lo,hi))
def cap(S,a,b,r,mat):
    a=V(*a);b=V(*b);lo=np.minimum(a,b)-r;hi=np.maximum(a,b)+r
    S.add(lambda p:sd_capsule(p,a,b,r),mat,bb=(lo,hi))
def tor(S,c,R,r,mat,axis='z'):
    c=V(*c);e=V(R+r,R+r,R+r);e[{'z':2,'y':1,'x':0}[axis]]=r
    S.add(lambda p:sd_torus(p,c,R,r,axis),mat,bb=(c-e,c+e))
def texmat(img,ext,base='si',ztop=-9):
    m=dict(M[base]);m['img']=img;m['ext']=ext;m['ztop']=ztop;return m
def sma(S,x,y,z,dirv,L=0.06):
    d=V(*dirv);p0=V(x,y,z)
    cyl(S,p0,p0+d*L*0.35,0.012,'gold');cyl(S,p0+d*L*0.35,p0+d*L*0.55,0.016,'steel');cyl(S,p0+d*L*0.55,p0+d*L,0.009,'gold')
def bonds(S,pts):
    for a,b in pts:
        a=V(*a);b=V(*b);m=(a+b)/2+V(0,0,0.006)
        cap(S,a,m,0.0007,'alu');cap(S,m,b,0.0007,'alu')
# ---------------- archetypes ----------------
def A_sc(kind='pair'):
    S=Scene();table(S)
    boxo(S,(0,0,0.025),(0.24,0.18,0.025),'gold',0.004)       # sample box base
    boxo(S,(0,0,0.052),(0.16,0.12,0.002),'pcb')
    img=T.sc_chip(kind)
    S.add(lambda p:sd_box(p,V(0,0,0.058),(0.07,0.07,0.004),0.0005),texmat(img,((-0.07,-0.07),(0.07,0.07)),'si',0.0615),bb=bb((0,0,0.058),(0.07,0.07,0.004)))
    for k in range(6):
        x=-0.06+0.024*k
        boxo(S,(x,0.1,0.0545),(0.007,0.012,0.0006),'gold',0.0005);boxo(S,(x,-0.1,0.0545),(0.007,0.012,0.0006),'gold',0.0005)
        bonds(S,[((x,0.066,0.062),(x,0.092,0.0552)),((x,-0.066,0.062),(x,-0.092,0.0552))])
    for k in range(3):
        y=-0.1+0.1*k;sma(S,0.24,y,0.025,(1,0,0));sma(S,-0.24,y,0.025,(-1,0,0))
    for (x,y) in [(-0.2,-0.14),(0.2,-0.14),(-0.2,0.14),(0.2,0.14)]:cyl(S,(x,y,0.05),(x,y,0.054),0.008,'steel')
    cam=dict(eye=(0.27,-0.38,0.33),tgt=(0,0,0.05),fov=34)
    lab={'chip':(0.02,0.0,0.062),'wire bonds':(-0.012,-0.078,0.062),'gold-plated sample box':(0.18,-0.15,0.04),'coaxial port':(0.27,-0.1,0.025),'circuit board':(0.12,0.09,0.055)}
    return S,cam,lab
def A_ph(kind='rings2'):
    S=Scene();table(S)
    boxo(S,(0,0,0.04),(0.12,0.1,0.04),'darkalu',0.004)
    img=T.ph_chip(kind)
    S.add(lambda p:sd_box(p,V(0,0,0.085),(0.06,0.06,0.005),0.0005),texmat(img,((-0.06,-0.06),(0.06,0.06)),'si',0.0895),bb=bb((0,0,0.085),(0.06,0.06,0.005)))
    for s in (-1,1):
        boxo(S,(s*0.09,0,0.087),(0.025,0.02,0.006),'glass',0.001)
        boxo(S,(s*0.135,0,0.06),(0.02,0.03,0.06),'alu',0.003)
        for k in range(4):
            y=-0.009+0.006*k;cap(S,(s*0.115,y,0.09),(s*0.28,y*3,0.13),0.0016,'yellowfib' if k%2==0 else 'bluefib')
    cyl(S,(0,0.1,0.16),(0,0.02,0.095),0.003,'steel')
    cyl(S,(0,0.13,0.17),(0,0.1,0.16),0.012,'black')
    cam=dict(eye=(0.30,-0.40,0.36),tgt=(0,0,0.075),fov=32)
    lab={'photonic chip':(0.03,-0.03,0.09),'fibre array':(-0.09,0.0,0.093),'fibres':(0.2,0.0,0.115),'electrical probe':(0,0.06,0.13),'stage':(0.1,-0.08,0.05)}
    S.glows.append((V(-0.066,0.0,0.089),(0.9,0.25,0.15),0.0025))
    return S,cam,lab
def A_gate(kind='dots'):
    S=Scene();table(S,0,'pcbb')
    boxo(S,(0,0,0.002),(0.25,0.2,0.002),'pcb')
    boxo(S,(0,0,0.006),(0.06,0.06,0.002),'gold',0.001)
    img=T.gate_chip(kind)
    S.add(lambda p:sd_box(p,V(0,0,0.011),(0.045,0.045,0.003),0.0004),texmat(img,((-0.045,-0.045),(0.045,0.045)),'si',0.0138),bb=bb((0,0,0.011),(0.045,0.045,0.003)))
    for k in range(10):
        x=-0.04+0.0089*k
        for s in (-1,1):
            boxo(S,(x,s*0.085,0.0045),(0.003,0.012,0.0006),'gold',0.0004)
            bonds(S,[((x,s*0.0405,0.014),(x,s*0.078,0.005))])
    for k in range(5):
        x=-0.2+0.1*k;cyl(S,(x,-0.19,0.004),(x,-0.19,0.03),0.01,'gold')
    cam=dict(eye=(0.16,-0.22,0.2),tgt=(0,0,0.01),fov=30)
    lab={'gate electrodes':(0.0,0.0,0.014),'device chip':(0.035,-0.035,0.014),'wire bonds':(0.03,-0.06,0.008),'carrier board':(0.15,0.1,0.004)}
    return S,cam,lab
def A_uhv(kind='atoms',beams=True):
    S=Scene();table(S)
    R=0.16;H=0.07;c=V(0,0,0.2)
    def octa(p):
        q=p-c;d=-1e9
        for t in np.arange(8)*np.pi/4:d=np.maximum(d,q[:,0]*np.cos(t)+q[:,1]*np.sin(t)-R)
        d=np.maximum(d,np.abs(q[:,2])-H);return d
    S.add(octa,'steel',bb=(c-V(R+.01,R+.01,H+.01),c+V(R+.01,R+.01,H+.01)))
    for t in np.arange(8)*np.pi/4:
        n=V(np.cos(t),np.sin(t),0);a=c+n*(R*0.98);b=c+n*(R+0.025)
        cyl(S,a,b,0.05,'steel');cyl(S,b,b+n*0.004,0.035,'glass')
    cyl(S,c+V(0,0,H),c+V(0,0,H+0.02),0.12,'steel');cyl(S,c+V(0,0,H+0.02),c+V(0,0,H+0.024),0.08,'glass')
    tor(S,c+V(0,0,H+0.05),0.13,0.018,'cuwire');tor(S,c-V(0,0,H+0.03),0.13,0.018,'cuwire')
    cyl(S,c+V(0,0,H+0.12),c+V(0,0,H+0.26),0.045,'black')
    cyl(S,(0,0,0),(0,0,c[2]-H),0.05,'steel')
    for x,y in [(0.35,-0.25),(-0.35,-0.25),(0.4,0.3)]:
        cyl(S,(x,y,0),(x,y,0.2),0.012,'steel');boxo(S,(x,y,0.215),(0.015,0.03,0.03),'black',0.004)
        cyl(S,(x*0.955,y*0.955,0.215),(x*0.94,y*0.94,0.215),0.024,'film')
    if beams:
        S.beam([V(0.335,-0.24,0.215),c],(0.9,0.15,0.1),0.002);S.beam([V(-0.335,-0.24,0.215),c],(0.9,0.15,0.1),0.002);S.beam([V(0.38,0.285,0.215),c],(0.25,0.3,1.0),0.002)
    S.glows.append((c,(0.5,0.6,1.2),0.006))
    cam=dict(eye=(0.75,-0.95,0.75),tgt=(0,0,0.2),fov=33)
    lab={'vacuum chamber':(0.16,-0.06,0.17),'viewport':(0.13,-0.13,0.2),'bias coil':(-0.1,-0.08,0.29),'objective':(0,0,0.38),'laser beams':(0.25,-0.18,0.2),'atoms':(0,0,0.2)}
    return S,cam,lab
def A_coils(kind='helm'):
    S=Scene();table(S)
    boxo(S,(0,0,0.01),(0.3,0.3,0.01),'alu')
    c=V(0,0,0.22)
    if kind=='helm':
        for s in (-1,1):
            tor(S,c+V(s*0.09,0,0),0.15,0.03,'cuwire','x');boxo(S,(s*0.09,0,0.06),(0.02,0.08,0.05),'darkalu')
    elif kind=='three':
        tor(S,c,0.17,0.016,'red','z');tor(S,c,0.17,0.016,'cuwire','y');tor(S,c,0.17,0.016,'blue','x')
        for x,y in [(-0.12,-0.12),(0.12,0.12),(0.12,-0.12),(-0.12,0.12)]:cyl(S,(x,y,0.02),(x*0.6,y*0.6,0.09),0.008,'teflon')
    elif kind=='axes':
        for ax,col,sz in [('x','cuwire',0.21),('y','copper',0.19),('z','cuwire',0.17)]:
            for s in (-1,1):
                o=V(0,0,0);o['xyz'.index(ax)]=s*sz
                h=[sz,sz,sz];h['xyz'.index(ax)]=0.008
                S.add(lambda p,o=o+c,h=h:np.maximum(sd_box(p,o,h,0.004),-sd_box(p,o,[x-0.022 if x>0.01 else 0.02 for x in h],0.004)),col,bb=bb(o+c,np.array(h)+0.01))
    elif kind=='torus':
        tor(S,c,0.12,0.045,'glass','z');tor(S,c,0.12,0.047,'cuwire','z') if False else None
        for s in (-1,1):tor(S,c+V(0,0,s*0.12),0.2,0.022,'cuwire','z')
    cyl(S,(0,0,0.02),c-V(0,0,0.02),0.012,'teflon');boxo(S,c,(0.025,0.025,0.012),'ceramic',0.002)
    cam=dict(eye=(0.85,-0.95,0.62),tgt=(0,0,0.2),fov=33)
    lab={'coil':(0.09,0.0,0.37) if kind=='helm' else (0.0,-0.17,0.22),'sample holder':(0.02,-0.02,0.23),'non-magnetic support':(0,0,0.12),'base plate':(0.25,-0.25,0.02)}
    return S,cam,lab
def A_cryo(kind='crystal'):
    S=Scene();table(S,0,'darkalu')
    zs=[0.55,0.40,0.27]
    for z in zs:cyl(S,(0,0,z),(0,0,z+0.012),0.2,'gold')
    for z0,z1 in zip(zs[1:],zs[:-1]):
        for t in np.arange(4)*np.pi/2+0.4:cyl(S,(0.16*np.cos(t),0.16*np.sin(t),z0+0.012),(0.16*np.cos(t),0.16*np.sin(t),z1),0.008,'steel')
    for k in range(5):
        t=-0.9+0.3*k;x=0.12*np.cos(t);y=0.12*np.sin(t)
        cap(S,(x,y,0.6),(x,y,0.15),0.0035,'steel');cyl(S,(x,y,0.47),(x,y,0.49),0.008,'gold')
    cyl(S,(0,0,0.27),(0,0,0.16),0.03,'gold');boxo(S,(0,0,0.13),(0.06,0.06,0.03),'copper',0.003)
    boxo(S,(0,0,0.13),(0.02,0.013,0.008),'sapph',0.002)
    for s in (-1,1):tor(S,(s*0.035,0,0.13),0.025,0.008,'cuwire','x')
    S.beam([V(-0.5,-0.3,0.13),V(0,0,0.13)],(0.9,0.2,0.15),0.0018)
    cam=dict(eye=(0.75,-1.05,0.55),tgt=(0,0,0.3),fov=36)
    lab={'cold plate':(0.18,-0.06,0.276),'coaxial lines':(0.11,-0.1,0.35),'cold mount':(0.06,-0.04,0.12),'crystal':(0.0,-0.013,0.135),'coil':(0.045,0.0,0.155)}
    return S,cam,lab
def A_optics(kind='bench'):
    S=Scene();table(S)
    boxo(S,(-0.45,-0.1,0.05),(0.12,0.06,0.05),'black',0.006)
    def mount(x,y,ang,kindm='mirror'):
        cyl(S,(x,y,0),(x,y,0.09),0.008,'steel');boxo(S,(x,y,0.11),(0.012,0.025,0.025),'black',0.003)
        n=V(np.cos(ang),np.sin(ang),0);cyl(S,V(x,y,0.11)+n*0.012,V(x,y,0.11)+n*0.016,0.018,'film' if kindm=='mirror' else 'glass')
    pts=[V(-0.33,-0.1,0.11),V(-0.05,-0.1,0.11),V(-0.05,0.15,0.11),V(0.25,0.15,0.11),V(0.25,-0.1,0.11)]
    mount(-0.05,-0.1,np.pi*0.75);mount(-0.05,0.15,-np.pi*0.25);mount(0.25,0.15,-np.pi*0.75)
    cyl(S,(0.1,0.15,0.0),(0.1,0.15,0.09),0.008,'steel');cyl(S,(0.095,0.15,0.11),(0.105,0.15,0.11),0.03,'glass')
    boxo(S,(0.25,-0.1,0.09),(0.04,0.04,0.04),'alu',0.004);boxo(S,(0.25,-0.1,0.135),(0.015,0.015,0.006),'sapph',0.002)
    boxo(S,(0.25,-0.3,0.1),(0.05,0.06,0.05),'darkalu',0.005);cyl(S,(0.25,-0.24,0.11),(0.25,-0.2,0.11),0.025,'black')
    S.beam(pts,(1.0,0.2,0.1),0.0022);S.beam([V(0.25,-0.1,0.13),V(0.25,-0.22,0.11)],(0.2,0.9,0.3),0.0015)
    cam=dict(eye=(0.55,-0.9,0.6),tgt=(-0.02,0,0.08),fov=36)
    lab={'laser':(-0.45,-0.16,0.08),'mirror':(-0.05,0.15,0.13),'lens':(0.1,0.15,0.14),'sample stage':(0.29,-0.1,0.1),'detector':(0.3,-0.3,0.12)}
    return S,cam,lab
def A_dac():
    S=Scene();table(S)
    cyl(S,(0,0,0.0),(0,0,0.06),0.12,'steel');cyl(S,(0,0,0.075),(0,0,0.14),0.12,'steel')
    for t in np.arange(4)*np.pi/2+0.78:cyl(S,(0.09*np.cos(t),0.09*np.sin(t),0.02),(0.09*np.cos(t),0.09*np.sin(t),0.16),0.009,'alu')
    cyl(S,(0,0,0.06),(0,0,0.075),0.03,'alu')
    S.add(lambda p:np.maximum(sd_cyl(p,V(0,0,0.04),V(0,0,0.067),0.02),(_len(p[:,:2]))-(0.02-(0.067-p[:,2])*0.0)+(p[:,2]-0.06)*1.2),'diamond',bb=bb((0,0,0.055),(0.022,0.022,0.02)))
    cyl(S,(0,0,0.13),(0,0,0.18),0.04,'glass')
    S.glows.append((V(0,0,0.068),(1.0,0.4,0.2),0.004))
    cam=dict(eye=(0.35,-0.45,0.35),tgt=(0,0,0.08),fov=32)
    lab={'piston':(0,-0.12,0.11),'cylinder':(0.0,-0.12,0.03),'guide pins':(0.064,-0.064,0.16),'optical window':(0,-0.04,0.17),'sample chamber':(0,0,0.068)}
    return S,cam,lab
def A_billiard():
    S=Scene();table(S)
    S.add(lambda p:np.maximum(sd_box(p,V(0,0,0.03),(0.3,0.2,0.03),0.004),-sd_box(p,V(0,0,0.05),(0.27,0.17,0.025),0.002)),'alu',bb=bb((0,0,0.03),(0.31,0.21,0.04)))
    for x,y in [(-0.1,0.03),(0.12,-0.05)]:cyl(S,(x,y,0.025),(x,y,0.06),0.035,'alu')
    boxo(S,(0.05,0.32,0.012),(0.3,0.2,0.012),'alu',0.004)
    for x in (-0.2,0.2):sma(S,x,0,0.07,(0,0,1),0.06)
    cam=dict(eye=(0.45,-0.65,0.6),tgt=(0,0.05,0.03),fov=36)
    lab={'cavity floor':(0.2,-0.1,0.026),'post':(0.12,-0.05,0.06),'antenna port':(0.2,0,0.12),'lid (removed)':(0.15,0.4,0.025)}
    return S,cam,lab
def A_lattice(kind='chain'):
    S=Scene();table(S)
    for s in (-1,1):boxo(S,(s*0.3,0,0.06),(0.05,0.08,0.06),'copper',0.004)
    if kind=='chain':
        xs=np.linspace(-0.22,0.22,9)
        for x in xs:boxo(S,(x,0,0.06),(0.018,0.03,0.03),'steel',0.004);cyl(S,(x,0,0.0),(x,0,0.03),0.004,'black')
        for a,b in zip([-0.25]+list(xs),list(xs)+[0.25]):cap(S,(a+0.018,0,0.06),(b-0.018,0,0.06),0.004,'gold')
    else:
        tor(S,(0,0,0.08),0.14,0.022,'alu','z')
        for s in (-1,1):cap(S,(s*0.16,0,0.08),(s*0.25,0,0.08),0.006,'gold')
        for t in np.arange(3)*2*np.pi/3+0.5:cyl(S,(0.14*np.cos(t),0.14*np.sin(t),0),(0.14*np.cos(t),0.14*np.sin(t),0.058),0.003,'teflon')
    cam=dict(eye=(0.4,-0.7,0.45),tgt=(0,0,0.06),fov=34)
    lab={'hot bath':(-0.3,-0.08,0.1),'cold bath':(0.3,-0.08,0.1),'elastic links':(0.03,0,0.065),'masses' if kind=='chain' else 'ring':(-0.11,-0.03,0.07) if kind=='chain' else (0,-0.14,0.1)}
    return S,cam,lab
def A_cable():
    S=Scene();table(S)
    layers=[(0.02,'copper'),(0.032,'black'),(0.036,'steel'),(0.046,'film'),(0.05,'gold'),(0.06,'teflon'),(0.068,'black')]
    for k,(r,m) in enumerate(layers):
        L=0.62-0.06*k
        cyl(S,(-0.3,0,0.07),(-0.3+L,0,0.07),r,m)
    cam=dict(eye=(0.55,-0.42,0.25),tgt=(0.1,0,0.07),fov=34)
    lab={'former':(0.33,0,0.09),'REBCO tapes':(0.22,-0.04,0.08),'insulation':(0.05,-0.06,0.09),'cryostat wall':(-0.1,-0.068,0.09)}
    return S,cam,lab
def A_ridge():
    S=Scene();table(S)
    boxo(S,(0,0,0.03),(0.2,0.12,0.03),'gold',0.003)
    boxo(S,(0,0,0.075),(0.12,0.08,0.015),'si',0.001)
    boxo(S,(0,0,0.098),(0.12,0.012,0.008),'sin',0.001);boxo(S,(0,0,0.107),(0.115,0.007,0.0015),'gold',0.0005)
    boxo(S,(0,0.09,0.062),(0.08,0.02,0.002),'ceramic');boxo(S,(0,0.09,0.0645),(0.07,0.012,0.0006),'gold')
    for k in range(4):x=-0.08+0.05*k;bonds(S,[((x,0.005,0.109),(x,0.085,0.065))])
    S.beam([V(0.12,0,0.098),V(0.4,0,0.1)],(1.0,0.3,0.1),0.004)
    cam=dict(eye=(0.35,-0.42,0.33),tgt=(0,0,0.08),fov=30)
    lab={'laser ridge':(-0.06,-0.01,0.105),'top contact':(0.04,0,0.109),'wire bonds':(0.02,0.05,0.09),'emission facet':(0.12,0,0.098),'heat sink':(0.15,-0.1,0.05)}
    return S,cam,lab
# ================= R31 archetypes =================
def A_sc2(kind='line9'):
    S,cam,lab=A_sc('one')
    img=T.sc_chip2(kind)
    S.objs[3]=Obj(lambda p:sd_box(p,V(0,0,0.058),(0.07,0.07,0.004),0.0005),texmat(img,((-0.07,-0.07),(0.07,0.07)),'si',0.0615),bb=bb((0,0,0.058),(0.07,0.07,0.004)))
    return S,cam,lab
def A_gate2(kind='moire'):
    S,cam,lab=A_gate('dots')
    img=T.gate_chip2(kind)
    S.objs[3]=Obj(lambda p:sd_box(p,V(0,0,0.011),(0.045,0.045,0.003),0.0004),texmat(img,((-0.045,-0.045),(0.045,0.045)),'si',0.0138),bb=bb((0,0,0.011),(0.045,0.045,0.003)))
    if kind=='thermalhall':
        cyl(S,(0.0,0.0,0.03),(0.0,0.0,0.2),0.004,'alu')
    return S,cam,lab
def A_tweezer(kind='grid'):
    S=Scene();table(S)
    boxo(S,(0,0,0.16),(0.06,0.06,0.06),'glass',0.004)
    cyl(S,(0,0,0.0),(0,0,0.1),0.03,'steel')
    cyl(S,(0,0,0.23),(0,0,0.32),0.05,'black');cyl(S,(0,0,0.222),(0,0,0.23),0.035,'glass')
    for s in (-1,1):tor(S,(0,0,0.16+s*0.075),0.1,0.012,'cuwire')
    n=6 if kind=='grid' else 8
    for i in range(n):
        for j in range(n):
            x=(i-(n-1)/2)*0.006;y=(j-(n-1)/2)*0.006
            if kind=='disorder' and (i*7+j*3)%5==0:continue
            S.glows.append((V(x,y,0.16),(0.4,0.6,1.3),0.0022))
    boxo(S,(-0.32,0.15,0.08),(0.06,0.05,0.04),'darkalu',0.005);boxo(S,(-0.32,0.15,0.13),(0.03,0.03,0.008),'si',0.002)
    S.beam([V(-0.29,0.15,0.13),V(0,0.15,0.3),V(0,0,0.3)],(0.9,0.3,0.15),0.002)
    S.beam([V(0.35,0,0.16),V(0.0,0,0.16)],(0.3,0.3,1.0),0.002)
    cam=dict(eye=(0.6,-0.75,0.55),tgt=(0,0,0.15),fov=34)
    lab={'glass cell':(0.06,-0.06,0.2),'atom array':(0,0,0.16),'objective':(0,0.05,0.28),'spatial light modulator':(-0.32,0.15,0.14),'bias coils':(0.1,0,0.235)}
    return S,cam,lab
def A_cell(kind='box'):
    S=Scene();table(S)
    boxo(S,(0,0,0.2),(0.05,0.05,0.09),'glass',0.004)
    cyl(S,(0,0,0.11),(0,0,0.0),0.035,'steel');cyl(S,(0,0,0.03),(-0.25,0,0.03),0.03,'steel')
    for s in (-1,1):tor(S,(0,0,0.2+s*0.06),0.11,0.025,'cuwire')
    for s in (-1,1):boxo(S,(s*0.22,0.0,0.2),(0.02,0.04,0.04),'black',0.004)
    S.beam([V(-0.2,0,0.2),V(0.2,0,0.2)],(0.2,0.9,0.4),0.003)
    if kind=='stir':
        S.beam([V(0.0,0.3,0.32),V(0.0,0.0,0.2)],(0.3,0.3,1.0),0.0015)
        tor(S,(0,0,0.2),0.012,0.003,'film')
    else:
        S.beam([V(0,-0.3,0.2),V(0,0,0.2)],(0.6,0.2,0.9),0.003)
    S.glows.append((V(0,0,0.2),(0.5,0.9,0.6),0.006))
    cam=dict(eye=(0.6,-0.8,0.5),tgt=(0,0,0.18),fov=34)
    lab={'glass cell':(0.05,-0.05,0.26),'Feshbach coils':(0.11,0,0.26),'trap beams':(-0.12,0,0.2),'atom cloud':(0,0,0.2),'pumping line':(-0.2,0,0.03)}
    return S,cam,lab
def A_plasma():
    S=Scene();table(S)
    S.add(lambda p:np.abs(sd_sphere(p,V(0,0,0.3),0.25))-0.01,'steel',bb=bb((0,0,0.3),(0.27,0.27,0.27)))
    for t in np.linspace(0,2*np.pi,7)[:-1]:
        n=V(np.cos(t),np.sin(t),0.3);n=n/np.linalg.norm(n);a=V(0,0,0.3)+n*0.24;b=V(0,0,0.3)+n*0.34
        cyl(S,a,b,0.04,'steel');cyl(S,b,b+n*0.01,0.03,'glass')
        S.beam([b+n*0.15,V(0,0,0.3)],(0.3,0.9,0.4),0.002)
    for s in (0,1):cyl(S,(0.0,0,0.0),(0,0,0.05),0.12,'steel')
    S.glows.append((V(0,0,0.3),(1.4,0.8,0.4),0.01))
    cam=dict(eye=(1.0,-1.3,0.9),tgt=(0,0,0.3),fov=34)
    lab={'target chamber':(0.2,-0.12,0.35),'beam ports':(0.25,0.15,0.4),'laser beams':(0.35,-0.2,0.45),'compressed target':(0,0,0.3)}
    return S,cam,lab
def A_microcryo(kind='ringpillar'):
    S=Scene();table(S)
    cyl(S,(0,0,0),(0,0,0.18),0.12,'darkalu');cyl(S,(0,0,0.18),(0,0,0.19),0.09,'glass')
    img=T.pillar_chip(kind)
    S.add(lambda p:sd_box(p,V(0,0,0.165),(0.03,0.03,0.003),0.0004),texmat(img,((-0.03,-0.03),(0.03,0.03)),'si',0.1675),bb=bb((0,0,0.165),(0.03,0.03,0.003)))
    cyl(S,(0,0,0.3),(0,0,0.22),0.03,'black');cyl(S,(0,0,0.36),(0,0,0.3),0.05,'black')
    col=(0.6,0.2,1.0) if kind=='crystal' else (1.0,0.25,0.15)
    S.beam([V(-0.4,0,0.32),V(-0.06,0,0.32),V(0,0,0.168)],col,0.002)
    boxo(S,(-0.46,0,0.3),(0.06,0.05,0.04),'black',0.005)
    boxo(S,(0.3,0,0.33),(0.05,0.05,0.05),'darkalu',0.005);S.beam([V(0,0,0.22),V(0,0,0.33),V(0.25,0,0.33)],(0.9,0.8,0.3),0.0012)
    S.glows.append((V(0,0,0.168),col,0.004))
    cam=dict(eye=(0.55,-0.75,0.55),tgt=(0,0,0.18),fov=34)
    lab={'optical cryostat':(0.12,-0.02,0.1),'sample':(0.0,0.0,0.168),'objective':(0,0.05,0.28),'pump laser':(-0.46,0,0.32),'spectrometer':(0.3,0,0.36)}
    return S,cam,lab
def A_penning():
    S=Scene();table(S)
    cyl(S,(-0.4,0,0.2),(0.4,0,0.2),0.17,'white')
    S.add(lambda p:-sd_cyl(p,V(-0.41,0,0.2),V(0.41,0,0.2),0.09),'white',bb=bb((0,0,0.2),(0.42,0.18,0.18)))
    for k in range(13):
        x=-0.33+0.055*k;cyl(S,(x,0,0.2),(x+0.045,0,0.2),0.035,'gold' if k%2 else 'copper')
    cyl(S,(-0.6,0,0.2),(-0.4,0,0.2),0.05,'steel');cyl(S,(0.4,0,0.2),(0.62,0,0.2),0.05,'steel')
    S.beam([V(0.9,-0.4,0.2),V(0.62,0,0.2),V(-0.2,0,0.2)],(0.5,0.3,1.2),0.002)
    S.glows.append((V(0.03,0,0.2),(1.2,0.3,0.9),0.006))
    for x in (-0.3,0.3):boxo(S,(x,0,0.015),(0.05,0.2,0.015),'darkalu',0.004)
    cam=dict(eye=(0.6,-1.1,0.55),tgt=(0,0,0.2),fov=34)
    lab={'superconducting magnet':(0.15,-0.17,0.3),'electrode stack':(-0.1,0,0.24),'antihydrogen cloud':(0.03,0,0.2),'laser window':(0.62,0,0.25),'cryostat feed':(-0.6,0,0.25)}
    return S,cam,lab
def A_iontrap():
    S=Scene();table(S)
    boxo(S,(0,0,0.03),(0.12,0.08,0.03),'ceramic',0.003)
    for sx in (-1,1):
        for sy in (-1,1):
            S.add(lambda p,sx=sx,sy=sy:sd_box(p,V(0,sy*0.012,0.075+sx*0.012),(0.07,0.004,0.006),0.001),'gold',bb=bb((0,sy*0.012,0.075+sx*0.012),(0.08,0.006,0.008)))
    for x in (-0.085,0.085):cyl(S,(x,0,0.06),(x,0,0.09),0.006,'steel')
    for k in range(5):S.glows.append((V(-0.008+0.004*k,0,0.075),(0.4,0.5,1.4),0.0016))
    S.beam([V(-0.3,-0.2,0.075),V(0.3,0.2,0.075)],(0.3,0.2,1.0),0.0015)
    S.beam([V(0,-0.3,0.075),V(0,0.3,0.075)],(1.0,0.3,0.15),0.0012)
    cyl(S,(0,0,0.2),(0,0,0.13),0.03,'black')
    cam=dict(eye=(0.22,-0.32,0.22),tgt=(0,0,0.07),fov=32)
    lab={'blade electrodes':(0.04,0.012,0.09),'ion string':(0,0,0.075),'endcap':(0.085,0,0.09),'cooling beam':(0.2,0.13,0.075),'imaging objective':(0,0.03,0.17)}
    return S,cam,lab
def A_cuvette():
    S=Scene();table(S)
    boxo(S,(0,0,0.06),(0.05,0.05,0.06),'darkalu',0.004)
    boxo(S,(0,0,0.15),(0.012,0.012,0.03),'glass',0.001)
    boxo(S,(0,0,0.14),(0.010,0.010,0.018),'yellowfib',0.0005)
    for (x,y,c) in [(-0.35,-0.05,(1.0,0.3,0.1)),(-0.35,0.05,(1.0,0.5,0.1)),(-0.35,0.0,(0.9,0.2,0.6))]:
        S.beam([V(x,y,0.16),V(-0.1,y*0.5,0.16),V(0,0,0.15)],c,0.0015)
    S.beam([V(0,0,0.15),V(0.35,0.03,0.16)],(0.9,0.9,0.3),0.0015)
    for x,y in [(-0.1,-0.025),(-0.1,0.025),(-0.1,0)]:cyl(S,(x,y,0.0),(x,y,0.15),0.006,'steel');boxo(S,(x,y,0.16),(0.01,0.015,0.015),'black',0.002)
    boxo(S,(0.4,0.03,0.12),(0.05,0.06,0.06),'darkalu',0.005)
    cam=dict(eye=(0.45,-0.65,0.45),tgt=(0,0,0.13),fov=34)
    lab={'protein sample cuvette':(0.0,-0.012,0.18),'phase-matched pulses':(-0.25,-0.04,0.16),'signal to spectrometer':(0.2,0.02,0.16),'temperature-controlled holder':(0.05,-0.05,0.06),'spectrometer':(0.4,0.03,0.18)}
    return S,cam,lab
def A_shaper():
    S=Scene();table(S)
    boxo(S,(-0.5,0,0.05),(0.1,0.06,0.05),'black',0.006)
    def mt(x,y,m,sz=(0.004,0.03,0.03)):
        cyl(S,(x,y,0),(x,y,0.08),0.007,'steel');boxo(S,(x,y,0.11),sz,m,0.002)
    mt(-0.3,0,'film');mt(-0.15,0.12,'glass',(0.006,0.035,0.035));mt(0.0,0.24,'si',(0.004,0.05,0.03));mt(0.15,0.12,'glass',(0.006,0.035,0.035));mt(0.3,0,'film')
    S.beam([V(-0.4,0,0.11),V(-0.3,0,0.11),V(-0.15,0.12,0.11),V(0.0,0.24,0.11),V(0.15,0.12,0.11),V(0.3,0,0.11),V(0.48,0,0.11)],(1.0,0.2,0.1),0.002)
    cyl(S,(0.55,0,0.11),(0.7,0,0.11),0.03,'glass');cyl(S,(0.7,0,0.11),(0.72,0,0.11),0.035,'steel')
    S.glows.append((V(0.62,0,0.11),(0.8,0.3,1.0),0.008))
    cam=dict(eye=(0.6,-0.9,0.6),tgt=(0.1,0.08,0.08),fov=36)
    lab={'femtosecond laser':(-0.5,-0.06,0.08),'grating':(-0.3,0,0.14),'lens':(-0.15,0.12,0.15),'pulse-shaping SLM':(0.0,0.24,0.14),'gas cell (CH3I)':(0.62,0,0.15)}
    return S,cam,lab
# ================= R31b: unique scenes =================
import json as _json
SPECS=_json.load(open('specs.json')) if __import__('os').path.exists('specs.json') else {}
def A_scS(key):
    S,cam,lab=A_sc('one');img=T.spec_chip(SPECS[key],'sc')
    S.objs[3]=Obj(lambda p:sd_box(p,V(0,0,0.058),(0.07,0.07,0.004),0.0005),texmat(img,((-0.07,-0.07),(0.07,0.07)),'si',0.0615),bb=bb((0,0,0.058),(0.07,0.07,0.004)));return S,cam,lab
def A_phS(key):
    S,cam,lab=A_ph('ring1');img=T.spec_chip(SPECS[key],'ph')
    S.objs[2]=Obj(lambda p:sd_box(p,V(0,0,0.085),(0.06,0.06,0.005),0.0005),texmat(img,((-0.06,-0.06),(0.06,0.06)),'si',0.0895),bb=bb((0,0,0.085),(0.06,0.06,0.005)));return S,cam,lab
def A_gateS(key):
    S,cam,lab=A_gate('dots');img=T.spec_chip(SPECS[key],'gate')
    S.objs[3]=Obj(lambda p:sd_box(p,V(0,0,0.011),(0.045,0.045,0.003),0.0004),texmat(img,((-0.045,-0.045),(0.045,0.045)),'si',0.0138),bb=bb((0,0,0.011),(0.045,0.045,0.003)));return S,cam,lab
def A_tweezer2(kind):
    S=Scene();table(S)
    boxo(S,(0,0,0.16),(0.06,0.06,0.06),'glass',0.004);cyl(S,(0,0,0.0),(0,0,0.1),0.03,'steel')
    cyl(S,(0,0,0.23),(0,0,0.32),0.05,'black');cyl(S,(0,0,0.222),(0,0,0.23),0.035,'glass')
    if kind=='ladder':
        pts=[((i-3)*0.007,s*0.004) for i in range(7) for s in (-1,1)]
        for x,y in pts:S.glows.append((V(x,y,0.16),(1.2,0.5,0.9),0.0025))
        S.beam([V(-0.021,-0.004,0.16),V(0.021,0.004,0.16)],(0.9,0.3,0.9),0.0008)
        for s in (-1,1):boxo(S,(s*0.11,0,0.16),(0.006,0.05,0.05),'gold',0.001)
        lab={'glass cell':(0.06,-0.06,0.2),'Rydberg ladder':(0,0,0.16),'field plates':(0.11,0,0.2),'objective':(0,0.05,0.28)}
    else:
        for i in range(10):
            for j in range(10):S.glows.append((V((i-4.5)*0.005,(j-4.5)*0.005,0.16),(0.4,0.6,1.3),0.0018))
        S.beam([V(-0.35,-0.2,0.16),V(0,0,0.16)],(0.5,0.2,1.2),0.002);S.beam([V(0.35,-0.2,0.16),V(0,0,0.16)],(1.0,0.4,0.1),0.002)
        for x,y in [(-0.35,-0.2),(0.35,-0.2)]:boxo(S,(x,y,0.16),(0.04,0.04,0.03),'black',0.004)
        lab={'glass cell':(0.06,-0.06,0.2),'tweezer array':(0,0,0.16),'Rydberg lasers':(-0.25,-0.14,0.16),'AOD beam steering':(0.35,-0.2,0.19),'objective':(0,0.05,0.28)}
    cam=dict(eye=(0.6,-0.75,0.55),tgt=(0,0,0.15),fov=34);return S,cam,lab
def A_cell2(kind):
    S,cam,lab=A_cell('box')
    if kind=='impurity':
        S.glows.append((V(0.006,0.004,0.2),(1.3,0.5,0.2),0.004));S.beam([V(0,0.35,0.2),V(0,0,0.2)],(1.0,0.6,0.1),0.0015)
        lab={'glass cell':(0.05,-0.05,0.26),'box-trapped condensate':(0,0,0.2),'impurity atoms':(0.006,0.004,0.2),'RF antenna':(0.11,0,0.26)}
        cyl(S,(0.08,0.08,0.12),(0.08,0.08,0.3),0.006,'copper')
    return S,cam,lab
def A_cavity():
    S=Scene();table(S)
    boxo(S,(0,0,0.2),(0.1,0.06,0.005),'steel',0.002)
    for x in (-0.09,0.09):
        for y in (-0.05,0.05):cyl(S,(x,y,0.2),(x,y,0.3),0.005,'steel')
    boxo(S,(0,0,0.3),(0.1,0.06,0.005),'steel',0.002)
    for s,r in ((-1,0.02),(1,0.012)):cyl(S,(s*0.03,0,0.22),(s*0.05,0,0.22),r,'film');cyl(S,(s*0.05,0,0.22),(s*0.065,0,0.22),r*1.3,'ceramic')
    cyl(S,(0,0,0.05),(0,0,0.2),0.03,'steel');cyl(S,(-0.4,0,0.22),(-0.17,0,0.22),0.03,'glass')
    S.beam([V(-0.45,0,0.22),V(0.03,0,0.22)],(1.0,0.2,0.15),0.0018);S.glows.append((V(0,0,0.22),(1.2,0.4,0.3),0.004))
    cam=dict(eye=(0.5,-0.7,0.45),tgt=(0,0,0.22),fov=32)
    return S,cam,{'asymmetric mirrors':(0.04,0,0.24),'trapped atom':(0,0,0.22),'piezo mounts':(0.06,0,0.2),'input fibre':(-0.3,0,0.24)}
def A_iontrap2(kind):
    S,cam,lab=A_iontrap()
    if kind=='raman5':
        S.beams=[];S.beam([V(-0.3,-0.25,0.075),V(0,0,0.075)],(0.3,0.3,1.0),0.0015);S.beam([V(0.3,-0.25,0.075),V(0,0,0.075)],(0.5,0.2,1.0),0.0015)
        lab['cooling beam']=(0.15,-0.12,0.075);lab={**lab,'Raman beam pair':lab.pop('cooling beam')}
    elif kind=='fibre':
        cyl(S,(0,0.0,0.13),(0,0,0.2),0.03,'black');cap(S,(0,0.0,0.2),(0.25,0.2,0.26),0.003,'yellowfib')
        boxo(S,(0.3,0.22,0.03),(0.05,0.05,0.03),'darkalu',0.004);boxo(S,(0.3,0.22,0.063),(0.03,0.03,0.003),'sin',0.001)
        lab={'ion':(0,0,0.075),'collection lens':(0,0.03,0.17),'fibre':(0.15,0.12,0.23),'photonic middle station':(0.3,0.22,0.07)}
    elif kind=='rods':
        S.objs=[o for o in S.objs[:2]]
        for sx in (-1,1):
            for sy in (-1,1):cyl(S,(-0.08,sy*0.012,0.075+sx*0.012),(0.08,sy*0.012,0.075+sx*0.012),0.005,'steel')
        cyl(S,(0.1,0,0.075),(0.25,0,0.075),0.01,'glass')
        lab={'four-rod trap':(0.04,0.012,0.09),'ion cloud':(0,0,0.075),'gas inlet':(0.2,0,0.09),'imaging objective':(0,0.03,0.17)}
    return S,cam,lab
def A_fountain():
    S=Scene();table(S)
    cyl(S,(0,0,0.0),(0,0,0.9),0.045,'glass');cyl(S,(0,0,0.0),(0,0,0.05),0.09,'steel')
    for z in (0.15,0.45,0.75):tor(S,(0,0,z),0.07,0.015,'cuwire')
    S.add(lambda p:np.abs(sd_cyl(p,V(0,0,0.05),V(0,0,0.88),0.11))-0.004,'darkalu',bb=bb((0,0,0.47),(0.12,0.12,0.43)))
    for z in (0.3,0.6):S.glows.append((V(0,0,z),(0.6,0.8,1.3),0.007))
    S.beam([V(0,0,0.95),V(0,0,0.05)],(1.0,0.25,0.1),0.002)
    cam=dict(eye=(1.3,-1.6,0.9),tgt=(0,0,0.45),fov=34)
    return S,cam,{'magnetic shield':(0.11,0,0.6),'vacuum tube':(0.04,0,0.82),'two atom clouds':(0,0,0.45),'Raman beam':(0,0,0.9),'source chamber':(0.09,0,0.03)}
def A_opt2(kind):
    S=Scene();table(S)
    if kind=='collide':
        for s in (-1,1):
            boxo(S,(s*0.5,0,0.06),(0.08,0.06,0.06),'black',0.006)
            S.add(lambda p,s=s:np.maximum(sd_sphere(p,V(s*0.14,0,0.12),0.06),-sd_sphere(p,V(s*0.1,0,0.12),0.055)),'film',bb=bb((s*0.14,0,0.12),(0.07,0.07,0.07)))
            S.beam([V(s*0.42,0,0.12),V(s*0.14,0,0.12),V(0,0,0.12)],(1.0,0.25,0.1) if s<0 else (0.3,0.4,1.0),0.003)
        S.glows.append((V(0,0,0.12),(1.4,1.2,1.0),0.008))
        lab={'high-power laser A':(-0.5,-0.06,0.1),'high-power laser B':(0.5,-0.06,0.1),'parabolic mirrors':(0.14,-0.04,0.16),'interaction point':(0,0,0.12)}
    elif kind=='cell':
        cyl(S,(-0.08,0,0.12),(0.08,0,0.12),0.03,'glass');S.glows.append((V(0,0,0.12),(1.2,0.7,0.2),0.012))
        for s in (-1,1):boxo(S,(0,0,0.12+s*0.05),(0.1,0.05,0.004),'gold',0.001);tor(S,(s*0.12,0,0.12),0.08,0.01,'cuwire','x')
        boxo(S,(-0.45,0,0.08),(0.08,0.05,0.05),'black',0.006);S.beam([V(-0.37,0,0.12),V(0.35,0,0.12)],(0.3,0.3,1.0),0.002)
        boxo(S,(0.42,0,0.1),(0.05,0.05,0.05),'darkalu',0.005)
        lab={'cesium vapour cell':(0,-0.03,0.13),'E-field plates':(0,0,0.17),'B-field coils':(0.12,0.08,0.12),'probe laser':(-0.45,0,0.12),'polarimeter':(0.42,0,0.15)}
    cam=dict(eye=(0.6,-0.9,0.55),tgt=(0,0,0.1),fov=36);return S,cam,lab
def A_torsion():
    S=Scene();table(S)
    tor(S,(0,0,0.06),0.12,0.035,'glass','z')
    cyl(S,(0,0,0.55),(0,0,0.14),0.0008,'steel');boxo(S,(0,0,0.13),(0.09,0.006,0.004),'gold',0.001);cyl(S,(0,0,0.136),(0,0,0.15),0.012,'film')
    for x,y in [(-0.2,-0.2),(0.2,-0.2),(0,0.25)]:cyl(S,(x,y,0),(x,y,0.6),0.01,'steel')
    boxo(S,(0,0,0.61),(0.25,0.25,0.01),'alu',0.003)
    S.beam([V(0.4,-0.3,0.15),V(0,0,0.143),V(0.4,0.2,0.16)],(1.0,0.2,0.1),0.0012)
    cam=dict(eye=(0.7,-0.9,0.55),tgt=(0,0,0.2),fov=34)
    return S,cam,{'twisted dielectric torus':(0.12,0,0.08),'torsion fibre':(0,0,0.35),'test mass':(0.06,0,0.135),'optical lever':(0.3,-0.2,0.15)}
def A_ecol(kind):
    S=Scene();table(S)
    if kind=='tem':
        zs=[0.1,0.2,0.3,0.4,0.5,0.6]
        cyl(S,(0,0,0),(0,0,0.08),0.14,'darkalu')
        for z in zs:cyl(S,(0,0,z-0.04),(0,0,z+0.03),0.08,'white');cyl(S,(0,0,z+0.03),(0,0,z+0.05),0.06,'steel')
        cyl(S,(0,0,0.65),(0,0,0.8),0.05,'steel');cyl(S,(0.08,0,0.32),(0.25,0,0.32),0.02,'steel')
        lab={'electron gun':(0,0,0.75),'condenser lenses':(0.08,0,0.55),'specimen holder':(0.2,0,0.33),'multi-pass mirror stack':(0.08,0,0.2),'camera':(0.14,0,0.05)}
        cam=dict(eye=(1.0,-1.3,0.8),tgt=(0,0,0.38),fov=34)
    else:
        cyl(S,(-0.45,0,0.12),(-0.2,0,0.12),0.04,'steel');cyl(S,(-0.2,0,0.12),(0.15,0,0.12),0.02,'glass')
        boxo(S,(0,0,0.12),(0.004,0.03,0.03),'gold',0.001)
        for s in (-1,1):tor(S,(-0.08,0,0.12),0.04,0.006,'cuwire','x')
        S.add(lambda p:sd_sphere(p,V(0.25,0,0.12),0.08),'steel',bb=bb((0.25,0,0.12),(0.09,0.09,0.09)))
        S.beam([V(-0.2,0,0.12),V(0.25,0,0.12)],(0.3,0.9,1.0),0.0012)
        lab={'electron source':(-0.4,0,0.17),'barrier':(0,0,0.16),'precession coils':(-0.08,0,0.17),'Mott spin analyser':(0.25,0,0.2)}
        cam=dict(eye=(0.5,-0.9,0.55),tgt=(-0.05,0,0.12),fov=36)
    return S,cam,lab
def A_lab(kind):
    S=Scene();table(S)
    if kind=='buffer':
        boxo(S,(-0.35,0,0.15),(0.1,0.1,0.15),'gold',0.006);cyl(S,(-0.25,0,0.15),(0.3,0,0.15),0.035,'steel')
        for x in (0.0,0.15):cyl(S,(x,0,0.15),(x+0.06,0,0.15),0.06,'steel')
        S.add(lambda p:sd_sphere(p,V(0.38,0,0.15),0.09),'steel',bb=bb((0.38,0,0.15),(0.1,0.1,0.1)))
        S.beam([V(-0.25,0,0.15),V(0.38,0,0.15)],(1.0,0.8,0.3),0.003);S.beam([V(0.38,-0.3,0.15),V(0.38,0.3,0.15)],(1.0,0.2,0.1),0.002)
        lab={'cryogenic buffer-gas cell':(-0.35,0,0.3),'molecular beam':(0.05,0,0.2),'laser-cooling region':(0.07,0,0.21),'molecule trap':(0.38,0,0.24)}
        cam=dict(eye=(0.7,-1.1,0.6),tgt=(0,0,0.15),fov=36)
    elif kind=='echem':
        for s in (-1,1):S.add(lambda p,s=s:np.maximum(np.abs(sd_cyl(p,V(s*0.12,0,0.0),V(s*0.12,0,0.22),0.08))-0.004,-p[:,2]+0.0),'glass',bb=bb((s*0.12,0,0.11),(0.09,0.09,0.12)))
        cyl(S,(-0.04,0,0.1),(0.04,0,0.1),0.03,'glass');boxo(S,(-0.12,0,0.1),(0.03,0.003,0.04),'gold',0.001);cyl(S,(0.12,0,0.05),(0.12,0,0.25),0.004,'steel')
        boxo(S,(-0.5,0,0.1),(0.07,0.05,0.05),'black',0.005);S.beam([V(-0.43,0,0.1),V(-0.12,0,0.1)],(0.9,0.6,0.2),0.004)
        lab={'gold-disk photoanode':(-0.12,0,0.14),'membrane bridge':(0,0,0.13),'counter electrode':(0.12,0,0.26),'illumination':(-0.45,0,0.15)}
        cam=dict(eye=(0.45,-0.75,0.5),tgt=(-0.05,0,0.1),fov=36)
    else:
        S.add(lambda p:np.maximum(sd_box(p,V(0,0,0.2),(0.25,0.2,0.2),0.005),-sd_box(p,V(0,-0.05,0.2),(0.24,0.2,0.19),0.005)),'black',bb=bb((0,0,0.2),(0.26,0.21,0.21)))
        cyl(S,(0,0,0.0),(0,0,0.03),0.06,'glass');cyl(S,(0,0,0.36),(0,0,0.25),0.05,'darkalu');boxo(S,(0,0,0.36),(0.08,0.08,0.03),'darkalu',0.004)
        for k in range(5):boxo(S,(-0.06+0.03*k,0,0.39),(0.008,0.07,0.01),'alu',0.002)
        S.glows.append((V(0,0,0.02),(0.4,1.0,0.5),0.004))
        lab={'light-tight enclosure':(0.2,-0.18,0.35),'cooled sCMOS camera':(0,0,0.38),'sample dish':(0,0,0.03),'collection objective':(0,0.05,0.26)}
        cam=dict(eye=(0.6,-0.9,0.6),tgt=(0,0,0.18),fov=36)
    return S,cam,lab
def A_coils2(kind):
    S=Scene();table(S);boxo(S,(0,0,0.01),(0.3,0.3,0.01),'alu');c=V(0,0,0.22)
    if kind=='ringtrap':
        for s in (-1,1):tor(S,c+V(0,0,s*0.08),0.16,0.02,'cuwire','z')
        for s in (-1,1):boxo(S,(s*0.2,0,0.22),(0.01,0.12,0.12),'copper',0.003)
        boxo(S,c,(0.05,0.05,0.05),'glass',0.003);tor(S,c,0.02,0.002,'film','z');S.glows.append((c,(0.5,0.8,1.3),0.005))
        lab={'bias coils':(0.16,0,0.3),'gradient plates':(0.2,0,0.3),'exchange-ring trap':(0,0,0.22),'glass cell':(0.05,-0.05,0.26)}
    elif kind=='nv':
        for ax in range(3):
            for s in (-1,1):
                o=V(0,0,0);o[ax]=s*0.13;cyl(S,c+o*0.9,c+o*1.15,0.07,'copper')
        boxo(S,c,(0.025,0.025,0.004),'diamond',0.001);S.glows.append((c+V(0,0,0.005),(1.3,0.3,0.2),0.004))
        cyl(S,c+V(0,0,0.08),c+V(0,0,0.25),0.03,'black');S.beam([c+V(0,0,0.25),c],(0.2,1.0,0.3),0.0015)
        lab={'gradient coil set':(0.13,0,0.25),'NV diamond with specimen':(0,0,0.23),'objective':(0,0,0.4)}
    else:
        for s in (-1,1):boxo(S,(s*0.07,0,0.22),(0.04,0.08,0.08),'steel',0.006);boxo(S,(s*0.035,0,0.22),(0.006,0.05,0.05),'red' if s<0 else 'blue',0.002)
        S.glows.append((c,(1.2,0.3,0.4),0.003));S.beam([V(-0.4,-0.3,0.22),c],(0.2,1.0,0.3),0.0015)
        cyl(S,(0,0,0.02),(0,0,0.12),0.02,'teflon')
        lab={'gradient magnet poles':(0.07,0,0.3),'levitated nanodiamond':(0,0,0.22),'microwave and green readout':(-0.25,-0.18,0.22)}
    cam=dict(eye=(0.85,-0.95,0.62),tgt=(0,0,0.2),fov=33);return S,cam,lab
def A_cryo2(kind):
    S,cam,lab=A_cryo('crystal')
    if kind=='eu':
        S.beam([V(0.5,-0.3,0.13),V(0,0,0.13)],(1.0,0.6,0.1),0.0018);lab['crystal']=(0,-0.013,0.135)
    elif kind=='ring':
        tor(S,(0,0.03,0.13),0.025,0.003,'glass','z');S.beam([V(0.5,0.3,0.13),V(0,0.03,0.13)],(0.3,0.9,0.4),0.0018);lab['ring waveguide']=(0,0.055,0.13)
    elif kind=='shell':
        S.add(lambda p:np.abs(sd_sphere(p,V(0,0,0.13),0.045))-0.003,'steel',bb=bb((0,0,0.13),(0.05,0.05,0.05)));S.glows.append((V(0,0,0.13),(1.2,0.3,0.4),0.004))
        lab={'cold plate':lab['cold plate'],'magnetized shell':(0.045,0,0.13),'levitated diamond':(0,0,0.13),'coaxial lines':lab['coaxial lines']}
    elif kind=='multipass':
        for t in np.linspace(0,2*np.pi,7)[:-1]:cyl(S,(0.08*np.cos(t),0.08*np.sin(t),0.13),(0.09*np.cos(t),0.09*np.sin(t),0.13),0.012,'film')
        for t in np.linspace(0,2*np.pi,7)[:-1]:S.beam([V(0.08*np.cos(t),0.08*np.sin(t),0.13),V(0.08*np.cos(t+2.1),0.08*np.sin(t+2.1),0.13)],(1.0,0.3,0.1),0.0012)
        lab['multipass mirrors']=(0.09,0,0.15)
    return S,cam,lab
def A_billiard2():
    S,cam,lab=A_billiard()
    for i in range(4):
        for j in range(3):cyl(S,(-0.18+0.12*i,-0.1+0.1*j,0.025),(-0.18+0.12*i,-0.1+0.1*j,0.045),0.015,'gold')
    boxo(S,(0,0,0.07),(0.25,0.15,0.003),'sapph',0.001)
    return S,cam,{'recessed posts':(-0.06,0,0.05),'cold receiver plate':(0.2,-0.12,0.075),'cavity floor':(0.2,-0.1,0.026)}
def A_qgm(kind='disorder'):
    S=Scene();table(S)
    boxo(S,(0,0,0.2),(0.07,0.07,0.035),'glass',0.004)
    cyl(S,(0,0,0.05),(0,0,0.15),0.045,'black');cyl(S,(0,0,0.15),(0,0,0.163),0.032,'glass')
    rng=np.random.default_rng(7)
    for i in range(9):
        for j in range(9):
            if rng.random()<0.72:
                jx,jy=rng.normal(0,0.0006,2);S.glows.append((V((i-4)*0.0045+jx,(j-4)*0.0045+jy,0.2),(0.4,0.7,1.3),0.0016))
    for a in (0,np.pi/2):
        d=V(np.cos(a),np.sin(a),0)
        S.beam([V(0,0,0.2)-d*0.42,V(0,0,0.2)+d*0.42],(1.0,0.2,0.1),0.0012)
        boxo(S,tuple(V(0,0,0.2)-d*0.45),(0.03,0.03,0.025),'darkalu',0.003)
    boxo(S,(0,0,0.5),(0.06,0.05,0.03),'black',0.004);boxo(S,(0,0,0.468),(0.035,0.025,0.002),'film',0.0005)
    S.beam([V(0,0,0.465),V(0,0,0.2)],(0.3,1.0,0.3),0.0025)
    cyl(S,(-0.25,0.2,0.0),(-0.25,0.2,0.5),0.012,'steel');boxo(S,(-0.125,0.2,0.5),(0.125,0.012,0.012),'steel',0.002)
    lab={'glass cell':(0.07,-0.07,0.23),'disordered 2D spin array':(0,0,0.2),'optical lattice beams':(-0.3,0,0.2),'DMD addressing projector':(0,0,0.53),'high-NA objective':(0,0.045,0.1)}
    cam=dict(eye=(0.75,-0.95,0.75),tgt=(0,0,0.25),fov=36);return S,cam,lab
def A_stir():
    S=Scene();table(S)
    S.add(lambda p:np.abs(sd_cyl(p,V(0,0,0.12),V(0,0,0.3),0.09))-0.003,'glass',bb=bb((0,0,0.21),(0.095,0.095,0.095)))
    cyl(S,(0,0,0.0),(0,0,0.12),0.05,'steel')
    for z in (0.1,0.32):tor(S,(0,0,z),0.13,0.016,'cuwire')
    S.glows.append((V(0,0,0.21),(0.5,0.7,1.2),0.022))
    for k in range(7):
        a=2*np.pi*k/6
        r=0 if k==6 else 0.011
        S.glows.append((V(r*np.cos(a),r*np.sin(a),0.21),(0.02,0.02,0.05),0.0025))
    for k in range(24):
        a=2*np.pi*k/24;S.glows.append((V(0.032*np.cos(a),0.032*np.sin(a),0.21),(0.9,0.5,1.3),0.0022))
    boxo(S,(0,0,0.56),(0.05,0.04,0.03),'darkalu',0.004)
    for s in (-1,1):S.beam([V(0,0,0.53),V(s*0.02,0.012,0.21)],(1.0,0.3,0.1),0.0015)
    lab={'glass cell':(0.09,-0.02,0.28),'ring trap':(0.032,0,0.21),'vortex lattice':(0,0,0.21),'rotating stirring beams':(0.01,0.006,0.38),'AOD stirrer':(0,0,0.59),'bias coils':(0.13,0,0.32)}
    cam=dict(eye=(0.55,-0.7,0.6),tgt=(0,0,0.25),fov=36);return S,cam,lab
def A_fountain2():
    S=Scene();table(S)
    cyl(S,(0,0,0.0),(0,0,0.9),0.045,'glass');cyl(S,(0,0,0.0),(0,0,0.05),0.09,'steel')
    for z in (0.15,0.45,0.75):tor(S,(0,0,z),0.07,0.015,'cuwire')
    S.add(lambda p:np.maximum(np.abs(sd_cyl(p,V(0,0,0.05),V(0,0,0.88),0.11))-0.004,-p[:,1]-0.0),'darkalu',bb=bb((0,0.06,0.47),(0.12,0.07,0.43)))
    for z in (0.3,0.6):S.glows.append((V(0,0,z),(0.6,0.8,1.3),0.009))
    S.beam([V(0,0,0.95),V(0,0,0.05)],(1.0,0.25,0.1),0.002)
    cam=dict(eye=(0.95,-1.25,0.8),tgt=(0,0,0.45),fov=36)
    return S,cam,{'magnetic shield (cut away)':(0.1,0.04,0.7),'vacuum tube':(0.04,0,0.82),'two atom clouds':(0,0,0.45),'Raman beam':(0,0,0.9),'source chamber':(0.09,0,0.03),'bias coils':(0.08,0,0.15)}
