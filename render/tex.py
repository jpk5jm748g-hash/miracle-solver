import numpy as np
from PIL import Image,ImageDraw,ImageFilter
SUB=(0.16,0.17,0.25);FILM=(0.62,0.64,0.68)
def canvas(n=2048,bg=SUB):
    im=Image.new('RGB',(n,n),tuple(int(255*c) for c in bg));return im,ImageDraw.Draw(im)
def fin(im,blur=0.6):
    a=np.asarray(im.filter(ImageFilter.GaussianBlur(blur)),float)/255;return a
def C(c):return tuple(int(255*x) for x in c)
def meander(d,x,y,L,w,turns,col,horiz=True,width=6):
    pts=[(x,y)];step=L/turns
    for k in range(turns):
        y2=y+(w if k%2==0 else -w) if False else None
    cx,cy=x,y
    for k in range(turns):
        ny=cy+(w if k%2==0 else 0)-(0 if k%2==0 else w)
        pts.append((cx,ny));cx+=step;pts.append((cx,ny));cy=ny
    d.line(pts,fill=col,width=width)
def transmon(d,x,y,s,col):
    d.rectangle([x-s,y-s*0.18,x+s,y+s*0.18],fill=col);d.rectangle([x-s*0.18,y-s,x+s*0.18,y+s],fill=col)
def sc_chip(kind='pair',n=2048):
    im,d=canvas(n);f=C(FILM)
    # ground plane with gaps look: film everywhere, then etch features (substrate colour)
    d.rectangle([0,0,n,n],fill=f);s=C(SUB)
    # bond pads perimeter
    for k in range(8):
        x=200+k*(n-400)/7
        for y in (60,n-160):d.rectangle([x-50,y,x+50,y+100],fill=s);d.rectangle([x-35,y+15,x+35,y+85],fill=f)
    # feedline
    d.line([(150,n*0.78),(n-150,n*0.78)],fill=s,width=34);d.line([(150,n*0.78),(n-150,n*0.78)],fill=f,width=14)
    pos={'pair':[(0.33,0.45),(0.67,0.45)],'one':[(0.5,0.45)],'three':[(0.25,0.45),(0.5,0.45),(0.75,0.45)],
         'row':[(0.15+0.7*k/4,0.45) for k in range(5)],
         'ring6':[(0.5+0.25*np.cos(t),0.42+0.25*np.sin(t)) for t in np.linspace(0,2*np.pi,7)[:-1]],
         'grid':[(0.2+0.6*i/4,0.3+0.3*j) for i in range(5) for j in range(2)],
         'grid16':[(0.25+0.5*i/3,0.15+0.5*j/3) for i in range(4) for j in range(4)],
         'loops':[(0.33,0.42),(0.67,0.42)],'squid3':[(0.5+0.22*np.cos(t),0.42+0.22*np.sin(t)) for t in np.linspace(0,2*np.pi,4)[:-1]],
         'four':[(0.2+0.2*k,0.45) for k in range(4)]}[kind]
    P=[(x*n,y*n) for x,y in pos]
    for (x,y) in P:
        sz=n*(0.05 if len(P)<=6 else 0.035)
        if kind in('loops','squid3'):
            d.ellipse([x-sz*1.6,y-sz*1.6,x+sz*1.6,y+sz*1.6],fill=s);d.ellipse([x-sz*1.25,y-sz*1.25,x+sz*1.25,y+sz*1.25],fill=f)
            d.ellipse([x-sz,y-sz,x+sz,y+sz],fill=s);d.rectangle([x-6,y-sz*1.6,x+6,y-sz],fill=f)
        else:
            transmon(d,x,y,sz*1.25,s);transmon(d,x,y,sz,f)
        # readout resonator meander to feedline
        xs=x-60;yy=y+sz*1.3;pts=[(x,yy)];cy=yy;cx=x
        for k in range(7):
            cx2=cx+(120 if k%2==0 else -120);pts+= [(cx2,cy),(cx2,cy+28)];cx=cx2;cy+=28
        pts.append((cx,n*0.78-30))
        d.line(pts,fill=s,width=16);d.line(pts,fill=f,width=6)
    # couplers between neighbours
    for (a,b) in zip(P,P[1:]+([P[0]] if kind in('ring6','squid3') else [])):
        d.line([a,b],fill=s,width=22);d.line([a,b],fill=f,width=8)
    return fin(im)
def ph_chip(kind='rings2',n=2048,bg=(0.30,0.18,0.40)):
    im,d=canvas(n,bg);w=C((0.80,0.70,0.95));y0=n*0.5
    # bus waveguides
    def ring(x,y,r,wd=9):d.ellipse([x-r,y-r,x+r,y+r],outline=w,width=wd)
    if kind=='rings2':
        d.line([(0,y0+260),(n,y0+260)],fill=w,width=9);ring(n*0.38,y0,240);ring(n*0.62,y0,240)
        d.line([(0,y0-260),(n,y0-260)],fill=w,width=9)
    elif kind=='ring1':
        d.line([(0,y0+330),(n,y0+330)],fill=w,width=9);ring(n*0.5,y0,310)
    elif kind=='lattice':
        for i in range(5):
            for j in range(5):ring(n*(0.15+0.175*i),n*(0.15+0.175*j),110,7)
        for i in range(4):
            for j in range(5):ring(n*(0.2375+0.175*i),n*(0.15+0.175*j),40,5)
    elif kind=='three':
        for k in range(3):
            y=n*(0.25+0.25*k);d.line([(0,y),(n,y)],fill=w,width=9);ring(n*0.5,y-150,140)
            d.rectangle([n*0.72,y-14,n*0.86,y+14],fill=C((0.85,0.75,0.3)))
    elif kind=='mzi':
        for k in (-1,1):d.line([(0,y0+k*40),(n*0.25,y0+k*40),(n*0.32,y0+k*200),(n*0.68,y0+k*200),(n*0.75,y0+k*40),(n,y0+k*40)],fill=w,width=9)
        d.rectangle([n*0.42,y0-230,n*0.58,y0-170],fill=C((0.85,0.75,0.3)))
    elif kind=='chain':
        d.line([(0,y0),(n,y0)],fill=w,width=9)
        for k,x in enumerate([0.2,0.4,0.6,0.8]):ring(n*x,y0-170,150)
        d.line([(n*0.05,y0+300),(n*0.95,y0+300)],fill=w,width=20)
    elif kind=='ridge':
        d.rectangle([n*0.44,0,n*0.56,n],fill=C((0.75,0.62,0.35)))
    # electrodes / pads
    for k in range(6):
        x=150+k*(n-300)/5;d.rectangle([x-60,n-170,x+60,n-60],fill=C((0.88,0.72,0.35)))
    # edge couplers
    return fin(im)
def gate_chip(kind='dots',n=2048):
    im,d=canvas(n,(0.20,0.22,0.24));g=C((0.88,0.73,0.38));g2=C((0.78,0.80,0.83))
    c=n/2
    if kind=='dots':
        for k in range(5):
            x=c+(k-2)*150;d.rectangle([x-25,c-500,x+25,c-40],fill=g)
            d.rectangle([x+50,c-420,x+90,c-30],fill=g2)
        d.rectangle([c-420,c+40,c+420,c+90],fill=g2);d.ellipse([c-60,c-700,c+60,c-580],fill=g)
    elif kind=='ring':
        d.ellipse([c-420,c-420,c+420,c+420],outline=g,width=70)
        for t in np.linspace(0,2*np.pi,9)[:-1]:
            x=c+600*np.cos(t);y=c+600*np.sin(t);d.line([(c+470*np.cos(t),c+470*np.sin(t)),(x,y)],fill=g2,width=40)
    elif kind=='wire':
        d.rectangle([150,c-25,n-150,c+25],fill=C((0.55,0.55,0.6)))
        for x in [250,n-250]:d.rectangle([x-90,c-300,x+90,c+300],fill=g)
        for k in range(6):x=500+k*180;d.rectangle([x-35,c+60,x+35,c+600],fill=g2)
    elif kind=='hall':
        d.ellipse([c-500,c-500,c+500,c+500],fill=C((0.35,0.37,0.42)));d.ellipse([c-220,c-220,c+220,c+220],fill=C((0.20,0.22,0.24)))
        for t in np.linspace(0,2*np.pi,9)[:-1]:d.rectangle([c+700*np.cos(t)-70,c+700*np.sin(t)-70,c+700*np.cos(t)+70,c+700*np.sin(t)+70],fill=g)
    elif kind=='corbino':
        for r,w in [(120,50),(320,40),(520,40),(720,60)]:d.ellipse([c-r,c-r,c+r,c+r],outline=g,width=w)
        d.ellipse([c-680,c-680,c+680,c+680],outline=C((0.4,0.42,0.48)),width=360)
        for r,w in [(120,50),(320,40),(520,40),(720,60)]:d.ellipse([c-r,c-r,c+r,c+r],outline=g,width=w)
    elif kind=='four':
        d.rectangle([c-500,c-160,c+500,c+160],fill=C((0.45,0.40,0.35)))
        for x in [c-600,c-200,c+200,c+600]:d.rectangle([x-90,c-400,x+90,c+400],fill=g)
    elif kind=='three':
        for k,x in enumerate([c-450,c,c+450]):d.rectangle([x-160,c-600,x+160,c+600],fill=g)
    elif kind=='ladder':
        for y in (c-120,c+120):d.rectangle([200,y-20,n-200,y+20],fill=g2)
        for x in range(260,n-200,160):d.rectangle([x-12,c-120,x+12,c+120],fill=g2)
        d.rectangle([c-50,c-500,c+50,c+500],fill=g)
    elif kind=='membrane':
        d.ellipse([c-750,c-750,c+750,c+750],fill=C((0.55,0.30,0.20)));d.ellipse([c-260,c-260,c+260,c+260],fill=C((0.20,0.22,0.24)))
        d.ellipse([c-520,c-520,c+520,c+520],outline=g,width=40)
    elif kind=='patch':
        for i in range(6):
            for j in range(4):
                x=300+i*290;y=500+j*330;d.ellipse([x-30,y-30,x+30,y+30],fill=g)
                if i<5:d.line([(x,y),(x+290,y)],fill=g2,width=14)
                if j<3:d.line([(x,y),(x,y+330)],fill=g2,width=14)
    for k in range(10):
        x=120+k*(n-240)/9
        d.rectangle([x-55,40,x+55,150],fill=g);d.rectangle([x-55,n-150,x+55,n-40],fill=g)
    return fin(im,0.8)
# ---- new textures (R31) ----
def sc_chip2(kind,n=2048):
    im,d=canvas(n);f=C(FILM);s=C(SUB)
    d.rectangle([0,0,n,n],fill=f)
    for k in range(8):
        x=200+k*(n-400)/7
        for y in (60,n-160):d.rectangle([x-50,y,x+50,y+100],fill=s);d.rectangle([x-35,y+15,x+35,y+85],fill=f)
    if kind=='line9':
        ys=n*0.42;d.line([(150,n*0.8),(n-150,n*0.8)],fill=s,width=34);d.line([(150,n*0.8),(n-150,n*0.8)],fill=f,width=14)
        xs=[n*(0.1+0.8*k/8) for k in range(9)]
        for a,b in zip(xs,xs[1:]):d.line([(a,ys),(b,ys)],fill=s,width=22);d.line([(a,ys),(b,ys)],fill=f,width=8)
        for k,x in enumerate(xs):
            transmon(d,x,ys,55,s);transmon(d,x,ys,42,f)
            pts=[(x,ys+70)];cy=ys+70
            for j in range(6):pts+=[(x+(40 if j%2==0 else -40),cy),(x+(40 if j%2==0 else -40),cy+40)];cy+=40
            pts.append((x,n*0.8-25));d.line(pts,fill=s,width=12);d.line(pts,fill=f,width=4)
            d.rectangle([x-12,ys-260,x+12,ys-80],fill=s)  # flux line
    elif kind=='usc':
        c=n/2;d.rectangle([c-420,c-300,c+420,c+300],fill=s);d.rectangle([c-380,c-260,c+380,c+260],fill=f)
        d.rectangle([c-380,c-30,c+380,c+30],fill=s);d.rectangle([c-360,c-14,c+360,c+14],fill=f)
        for x in (c-200,0,c+200):
            if x:d.rectangle([x-10,c-260,x+10,c-200],fill=s)
        pts=[(c-700,c+600)];cx=c-700
        for j in range(14):cx+=100;pts+=[(cx,c+600 if j%2 else c+450),(cx,c+450 if j%2 else c+600)]
        d.line(pts,fill=s,width=26);d.line(pts,fill=f,width=10)
        d.line([(c-700,c+525),(c-420,c+300)],fill=s,width=30)
    elif kind=='squidrow':
        y=n*0.45;d.line([(100,y),(n-100,y)],fill=s,width=60);d.line([(100,y),(n-100,y)],fill=f,width=30)
        for k in range(14):
            x=200+k*(n-400)/13;d.ellipse([x-45,y-45,x+45,y+45],fill=s);d.ellipse([x-30,y-30,x+30,y+30],fill=f);d.rectangle([x-6,y-45,x+6,y-30],fill=s)
        d.line([(100,y+300),(n-100,y+300)],fill=s,width=40);d.line([(100,y+300),(n-100,y+300)],fill=C((0.85,0.6,0.3)),width=16)
    return fin(im)
def gate_chip2(kind,n=2048):
    im,d=canvas(n,(0.20,0.22,0.24));g=C((0.88,0.73,0.38));g2=C((0.78,0.80,0.83));c=n/2
    if kind=='moire':
        d.polygon([(c-700,c-300),(c+600,c-500),(c+700,c+350),(c-500,c+520)],fill=C((0.45,0.52,0.62)))
        for k in range(-30,31):
            x=c+k*24;d.line([(x-600,c-500),(x+600,c+500)],fill=C((0.50,0.57,0.68)),width=3)
            d.line([(x-600,c+500),(x+600,c-500)],fill=C((0.50,0.57,0.68)),width=3)
        d.rectangle([c-450,c-80,c+450,c+80],fill=C((0.30,0.32,0.38)))
        for x in [c-450,c+450]:d.rectangle([x-90,c-200,x+90,c+200],fill=g)
        for x in [c-250,c,c+250]:
            d.rectangle([x-30,c-450,x+30,c-80],fill=g);d.rectangle([x-30,c+80,x+30,c+450],fill=g)
    elif kind=='hallbar6':
        d.polygon([(c-650,c-420),(c+680,c-380),(c+620,c+400),(c-600,c+450)],fill=C((0.48,0.44,0.40)))
        d.rectangle([c-500,c-70,c+500,c+70],fill=C((0.62,0.58,0.52)))
        for x in [c-560,c+560]:d.rectangle([x-80,c-220,x+80,c+220],fill=g)
        for x in [c-250,c+250]:
            d.rectangle([x-35,c-600,x+35,c-70],fill=g);d.rectangle([x-35,c+70,x+35,c+600],fill=g)
    elif kind=='thermalhall':
        d.rectangle([c-450,c-300,c+450,c+300],fill=C((0.55,0.30,0.25)))
        d.line([(c-420,c-250),(c-420,c+250)],fill=C((0.9,0.9,0.9)),width=30)
        for (x,y) in [(c-100,c-300),(c-100,c+300),(c+250,c-300),(c+250,c+300)]:
            d.rectangle([x-25,y-260 if y<c else y,x+25,y if y<c else y+260],fill=g);d.ellipse([x-60,y-60,x+60,y+60],fill=C((0.3,0.3,0.32)))
        d.rectangle([c+430,c-120,c+700,c+120],fill=C((0.85,0.55,0.25)))
    elif kind=='helix':
        d.rectangle([c-650,c-120,c-60,c+120],fill=g);d.rectangle([c+60,c-120,c+650,c+120],fill=g)
        for k in range(12):
            x=c-60+k*10;y=c+60*np.sin(k*0.9);d.ellipse([x-14,y-14,x+14,y+14],fill=C((0.3,0.75,0.45)))
        d.ellipse([c-300,c-600,c+300,c-350],outline=C((0.9,0.3,0.2)),width=12)
        d.rectangle([c-40,c+200,c+40,c+700],fill=g2)
    elif kind=='viscous':
        d.polygon([(c-700,c-200),(c+700,c-200),(c+700,c+200),(c-700,c+200)],fill=C((0.36,0.38,0.44)))
        d.rectangle([c-60,c-200,c+60,c-60],fill=C((0.20,0.22,0.24)));d.rectangle([c-60,c+60,c+60,c+200],fill=C((0.20,0.22,0.24)))
        for x in [c-700,c+700]:d.rectangle([x-100,c-260,x+100,c+260],fill=g)
        for x in [c-450,c-200,c+200,c+450]:d.rectangle([x-20,c-560,x+20,c-200],fill=g);d.rectangle([x-20,c+200,x+20,c+560],fill=g)
    for k in range(10):
        x=120+k*(n-240)/9;d.rectangle([x-55,40,x+55,150],fill=g);d.rectangle([x-55,n-150,x+55,n-40],fill=g)
    return fin(im,0.8)
def pillar_chip(kind,n=2048):
    im,d=canvas(n,(0.32,0.26,0.22));c=n/2
    if kind=='ringpillar':
        for t in np.linspace(0,2*np.pi,25)[:-1]:
            x=c+520*np.cos(t);y=c+520*np.sin(t);d.ellipse([x-55,y-55,x+55,y+55],fill=C((0.72,0.58,0.45)));d.ellipse([x-38,y-38,x+38,y+38],fill=C((0.82,0.68,0.52)))
        for i in range(-6,7):
            for j in range(-6,7):
                if i*i+j*j>58:d.ellipse([c+i*140-20,c+j*140-20,c+i*140+20,c+j*140+20],fill=C((0.6,0.5,0.4)))
    elif kind=='crystal':
        d.rectangle([c-500,c-400,c+500,c+400],fill=C((0.70,0.74,0.82)))
        d.rectangle([c-460,c-360,c+460,c+360],outline=C((0.85,0.88,0.92)),width=10)
    elif kind=='lhc':
        for k in range(9):
            t=k*2*np.pi/9;x=c+300*np.cos(t);y=c+300*np.sin(t);d.ellipse([x-80,y-80,x+80,y+80],fill=C((0.2,0.55,0.25)))
    return fin(im,1.0)
# ---- spec-driven chips (R31b) ----
def spec_chip(spec,base='sc',n=2048):
    if base=='sc':
        im,d=canvas(n);bg=C(FILM);fg=C(SUB);d.rectangle([0,0,n,n],fill=bg)
    elif base=='ph':
        im,d=canvas(n,(0.30,0.18,0.40));bg=None;fg=C((0.80,0.70,0.95))
    else:
        im,d=canvas(n,(0.20,0.22,0.24));bg=None;fg=C((0.78,0.80,0.83))
    gold=C((0.88,0.73,0.38));P=lambda x,y:(x*n,y*n)
    for it in spec:
        t=it[0]
        if t=='ring':
            _,x,y,r=it[:4];w=it[4] if len(it)>4 else 9;X,Y=P(x,y);R=r*n
            if base=='sc':d.ellipse([X-R-w,Y-R-w,X+R+w,Y+R+w],outline=fg,width=3*w);d.ellipse([X-R,Y-R,X+R,Y+R],outline=bg,width=w)
            else:d.ellipse([X-R,Y-R,X+R,Y+R],outline=fg,width=w)
        elif t=='line':
            pts=[P(a,b) for a,b in it[1]];w=it[2] if len(it)>2 else 9
            if base=='sc':d.line(pts,fill=fg,width=3*w);d.line(pts,fill=bg,width=w)
            else:d.line(pts,fill=fg,width=w)
        elif t=='tm':
            _,x,y,s=it;X,Y=P(x,y);S=s*n;transmon(d,X,Y,S*1.25,fg);transmon(d,X,Y,S,bg if bg else gold)
        elif t=='loop':
            _,x,y,r=it;X,Y=P(x,y);R=r*n;d.ellipse([X-R*1.3,Y-R*1.3,X+R*1.3,Y+R*1.3],fill=fg);d.ellipse([X-R,Y-R,X+R,Y+R],fill=bg if bg else C((0.2,0.22,0.24)));d.rectangle([X-6,Y-R*1.3,X+6,Y-R],fill=bg if bg else gold)
        elif t=='rect':
            _,x0,y0,x1,y1,col=it;c={'gold':gold,'fg':fg,'bg':bg or C((0.2,0.22,0.24)),'wg':C((0.80,0.70,0.95)),'red':C((0.75,0.3,0.25)),'grey':C((0.45,0.47,0.52)),'blue':C((0.3,0.45,0.8))}[col]
            d.rectangle([*P(x0,y0),*P(x1,y1)],fill=c)
        elif t=='dot':
            _,x,y,r,col=it;X,Y=P(x,y);R=r*n;d.ellipse([X-R,Y-R,X+R,Y+R],fill={'gold':gold,'fg':fg,'red':C((0.8,0.3,0.25)),'green':C((0.3,0.7,0.4))}[col])
        elif t=='meander':
            _,x,y,L,turns=it;pts=[P(x,y)];cx,cy=x,y
            for j in range(turns):cy2=cy+(0.03 if j%2==0 else -0.03);pts+=[P(cx,cy2)];cx+=L/turns;pts+=[P(cx,cy2)];cy=cy2
            if base=='sc':d.line(pts,fill=fg,width=27);d.line(pts,fill=bg,width=9)
            else:d.line(pts,fill=fg,width=9)
    if base=='sc':
        for k in range(8):
            x=200+k*(n-400)/7
            for y in (60,n-160):d.rectangle([x-50,y,x+50,y+100],fill=fg);d.rectangle([x-35,y+15,x+35,y+85],fill=bg)
    elif base=='ph':
        for k in range(6):x=150+k*(n-300)/5;d.rectangle([x-60,n-170,x+60,n-60],fill=gold)
    else:
        for k in range(10):x=120+k*(n-240)/9;d.rectangle([x-55,40,x+55,150],fill=gold);d.rectangle([x-55,n-150,x+55,n-40],fill=gold)
    return fin(im,0.6 if base!='gate' else 0.8)
