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
