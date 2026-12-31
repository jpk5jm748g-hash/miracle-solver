import sys,json,numpy as np,zlib
from PIL import Image
import scenes as SC
from rt import render,project
plan=json.load(open(sys.argv[4] if len(sys.argv)>4 else 'plan2.json'));k=sys.argv[1];p=plan[k]
args=[p['arg']] if p['arg'] else []
S,cam,lab=getattr(SC,p['arch'])(*args)
h=(zlib.crc32(k.encode())%1000)/1000;ang=np.radians(-14+28*h)
e=np.array(cam['eye'],float);t=np.array(cam['tgt'],float);v=e-t
R=np.array([[np.cos(ang),-np.sin(ang),0],[np.sin(ang),np.cos(ang),0],[0,0,1]]);e=t+R@v
W,H=int(sys.argv[2]) if len(sys.argv)>2 else 1200,int(sys.argv[3]) if len(sys.argv)>3 else 800
img=render(S,e,t,W=W,H=H,fov=cam['fov'])
img=np.nan_to_num(img)
im=Image.fromarray((img*255).astype(np.uint8))
im.save(f'out/{k}.jpg',quality=92)
L=[]
for name,P in lab.items():
    x,y=project(P,e,t,W,H,cam['fov']);L.append(dict(text=p['ren'].get(name,name),x=float(x),y=float(y)))
json.dump(L,open(f'out/{k}.json','w'))
print(k,'ok')
