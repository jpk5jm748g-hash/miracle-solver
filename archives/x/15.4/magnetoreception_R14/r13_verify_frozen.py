"""Recheck exact certificate from frozen R13 candidates, without numerical candidate solver."""
import r11_order3 as m
import r11_exact_energy as e
import numpy as np, json, hashlib
from fractions import Fraction as F
from scipy import sparse as sp
from pathlib import Path
j=json.load(open('r13_full_metric.json'));man=json.load(open('r9_H_manifest.json'))
for old in j['results']:
 th=old['theta'];path=Path(f'r13_candidate_{th}_3.npz');assert hashlib.sha256(path.read_bytes()).hexdigest()==old['candidate_sha256'];p=np.load(path);ins=m.states(3);outs=m.states(4);assert np.array_equal(p['indices'],ins)
 HH=[];err=[]
 for a in [0,1]:
  name=f'r9_H_{th}_{a}.npz';assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==man[name];hh,ee=m.hterms(sp.load_npz(name));HH.append(hh);err.append(ee)
 pp=m.vecP(ins);po=m.vecP(outs);n=len(outs);fp=np.r_[12*pp,9*pp];bo=np.r_[40*po,np.zeros(n,np.int64)];fo=np.r_[12*po,9*po];rr=[];ks=[F(6,5),F(9,10)];kt=[F(7,10),F(11,10)]
 for dual,bnum,x in [(False,bo,p['x']),(True,fo,p['y'])]:
  A,i,o,den=m.sparse_generator(HH[0],ks[0],kt[0],3,dual);B,_,_,_=m.sparse_generator(HH[1],ks[1],kt[1],3,dual);M=m.blocks([A,B],i,o,den,dual);rr.append(m.residual(M,x,bnum,den));del A,B,M
 r,s=rr;scale=den*m.QGRID;ix=np.searchsorted(outs,ins);ri=np.r_[r[ix],r[n+ix]];w=np.tile(m.spinweight(ins),2);base=F(m.scalar(fp,p['x'],w),40*m.QGRID*m.d)+F(m.scalar(p['y'],ri,w),m.QGRID*scale*m.d)
 nr,ns,cr=e.forms(r,s,outs,scale);assert [m.enc(q) for q in (nr,ns,cr)]==[old['nr'],old['ns'],old['cross']];c=base+cr/2;rad=m.sqrtup(nr*ns)/2;er=max(err)/F(7,10);assert [m.enc(max(F(0),c-rad-er)),m.enc(min(F(1),c+rad+er))]==old['interval_exact']
 print(th,'all exact residual forms and interval endpoints agree',flush=True)
a,b=[list(map(lambda v:F(*v),q['interval_exact'])) for q in j['results']];assert [m.enc(b[0]-a[1]),m.enc(b[1]-a[0])]==j['contrast_exact'];print('exact full contrast endpoints agree')
