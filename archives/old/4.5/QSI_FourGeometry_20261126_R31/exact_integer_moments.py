#!/usr/bin/env python3
"""Arithmetic-only certificate for ring-only L=2 structure-factor moments.
All arithmetic in Z and Fraction: no float, no eigenvalue solver.
The common momentum-dependent global phase is removed from M(q).
"""
import pathlib,json, csv
from fractions import Fraction
from qsi_core import Diamond
ROOT=pathlib.Path(__file__).resolve().parent
MOMENTA=[(1,0,0),(1,1,0),(1,1,1),(2,0,0),(0,1,1),(2,1,0),(2,2,0)]
AXES=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
IPOW=((1,0),(0,1),(-1,0),(0,-1))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def subtract(x,y):return tuple(a-b for a,b in zip(x,y))
def qform(z,n):
 n2=sum(a*a for a in n)
 rn=sum(n[i]*z[2*i] for i in range(3));im=sum(n[i]*z[2*i+1] for i in range(3))
 return n2*sum(k*k for k in z)-rn*rn-im*im

def one_momentum(d,states,indices,nb,h):
 ns=len(d.edges); nst=len(indices)
 assert ns==32 and nst==384
 n=(-h[0]+h[1]+h[2],h[0]-h[1]+h[2],h[0]+h[1]-h[2]);n2=sum(k*k for k in n)
 assert n2>0
 mv=[]
 for i in indices:
  s=states[i];z=[0]*6
  for eid,(u,v,r,a,b) in enumerate(d.edges):
   spin=1 if (s>>eid)&1 else -1
   phase=IPOW[(h[a-1] if a else 0)%4]
   sign=spin*(-1 if sum(h[k]*r[k] for k in range(3))%2 else 1)
   for j in range(3):
    z[2*j]+=sign*phase[0]*AXES[a][j]
    z[2*j+1]+=sign*phase[1]*AXES[a][j]
  mv.append(tuple(z))
 # |M|^2 = Q(A)/(12 Ns |n|^2), with A in Gaussian integers.
 denom=nst*12*ns*n2
 raw0=sum(qform(v,n) for v in mv)
 raw1=sum(qform(subtract(mv[i],mv[j]),n) for i in range(nst) for j in nb[i] if i<j)
 lap=[]
 for i in range(nst):
  assert len(nb[i])==8
  sm=[sum(mv[j][k] for j in nb[i]) for k in range(6)]
  lap.append(tuple(8*mv[i][k]-sm[k] for k in range(6)))
 raw2=sum(qform(a,n) for a in lap)
 total=[sum(v[k] for v in mv) for k in range(6)]
 raw_elastic=qform(total,n)
 result={'h':list(h),'q_cartesian_over_pi':list(n),'m0_exact':str(Fraction(raw0,denom)),'elastic_exact':str(Fraction(raw_elastic,denom*nst)), 'm1_over_g_exact':str(Fraction(raw1,denom)), 'm2_over_g2_exact':str(Fraction(raw2,denom)), 'raw_Q_sums': [raw0,raw1,raw2], 'denominator':denom,'method':'Gaussian-integer phase factors and rational transverse projector'}
 return result

def main():
 d=Diamond(2);states=d.ice_enumerate();ns=d.ring_graph(states)
 from scipy.sparse import csr_matrix
 from scipy.sparse.csgraph import connected_components
 row=[i for i,nb in enumerate(ns) for j in nb];col=[j for i,nb in enumerate(ns) for j in nb]
 G=csr_matrix(([1]*len(row),(row,col)),shape=(len(states),)*2)
 c,labels=connected_components(G,directed=False)
 from collections import Counter
 largest=max(Counter(labels),key=Counter(labels).get)
 ids=[i for i,label in enumerate(labels) if label==largest];lookup={j:i for i,j in enumerate(ids)}
 cnb=[[lookup[j] for j in ns[k]] for k in ids]
 results=[one_momentum(d,states,ids,cnb,h) for h in MOMENTA]
 p=ROOT/'data';p.mkdir(exist_ok=True)
 (p/'exact_integer_moments.json').write_text(json.dumps(results,indent=2))
 with open(p/'exact_integer_moments.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow(['h','m0','elastic','m1/g','m2/g^2'])
  for r in results:w.writerow([''.join(map(str,r['h'])),r['m0_exact'],r['elastic_exact'],r['m1_over_g_exact'],r['m2_over_g2_exact']])
 for x in results:print('h=',x['h'],'m0=',x['m0_exact'],'elastic=',x['elastic_exact'],'m1=',x['m1_over_g_exact'],'m2=',x['m2_over_g2_exact'])
if __name__=='__main__':main()
