"""Independent exact check of dissipative block assembly on all order-one sectors."""
import r11_exact_energy as v
import r11_order3 as m
import numpy as np, sympy as sy
from scipy import sparse as sp
from fractions import Fraction as F
import json
from pathlib import Path

# Independently recover D from forward and pairing-adjoint generators; commute cancellation includes all omitted rows.
ks=[F(6,5),F(9,10)];kt=[F(7,10),F(11,10)];hs=[m.hterms(sp.load_npz(f'r9_H_0_{i}.npz'))[0] for i in (0,1)];G=[]
for dual in (False,True):
 a,ins,outs,den=m.sparse_generator(hs[0],ks[0],kt[0],1,dual);b,_,_,_=m.sparse_generator(hs[1],ks[1],kt[1],1,dual);G.append(-m.blocks([a,b],ins,outs,den,dual))
n=len(ins);o=len(outs);rows=np.r_[np.full(o,3,np.int64),np.full(o,8,np.int64)];cols=np.r_[np.full(n,8,np.int64),np.full(n,3,np.int64)]
D=24*G[0]+G[1].multiply(rows[:,None]).multiply(cols[None,:]);D.eliminate_zeros();assert D.shape==(2*o,2*n)
a=m.digits(ins);bases=np.unique(ins-a[:,m.E[0]]*m.STR[m.E[0]]-a[:,m.E[1]]*m.STR[m.E[1]])
R=[];C=[];V=[];W=sy.diag(*([sy.Rational(11,3)]*16+[sy.Rational(11,8)]*16))
for base in bases:
 dec=int(m.decay20(m.digits(np.array([base])))[0]);dd,M=v.kernel(dec);GG=sy.Matrix(M.tolist())/dd;DD=GG.inv()*W;idx=np.searchsorted(ins,base+v.EID);odx=np.searchsorted(outs,base+v.EID);idx=np.r_[idx,n+idx];odx=np.r_[odx,o+odx]
 for i in range(32):
  for j in range(32):
   a=DD[i,j]*48*den;assert a.q==1
   if a:R.append(odx[i]);C.append(idx[j]);V.append(int(a))
B=sp.coo_matrix((np.array(V,np.int64),(R,C)),shape=D.shape).tocsr();diff=D-B;diff.eliminate_zeros();assert diff.nnz==0
x=json.load(open('r11_exact_energy_3.json'));y=json.load(open('r11_order3_3.json'));prev=json.load(open('r10_minres_2.json'))
xl,xu=map(lambda a:F(*a),x['contrast_exact']);yl,yu=map(lambda a:F(*a),y['contrast'][0]['interval_exact']);assert yl<xl<xu<yu
for row in x['results']:
 nr,ns,rad=F(*row['nr']),F(*row['ns']),F(*row['radius_exact']);assert 4*rad*rad>=nr*ns
print('PASS: independent exact weighted symmetric part, all',len(bases),'order-one nuclear sectors, including omitted support rows; exact radius rounding and enclosure nesting.')
