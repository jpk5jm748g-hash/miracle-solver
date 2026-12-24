import numpy as np, itertools
a=1j*np.sqrt(2)
M={'0':np.array([[0,1],[1,0]],complex),'A':a*np.array([[1,0],[0,0]]),'B':-a*np.array([[0,0],[0,1]])}
J=np.array([[0,1],[-1,0]],complex)
for L in range(3,10):
  d=1-(L%2)
  idx=lambda j,b:2*j+b
  E=set()
  for j in range(L): E.add(frozenset([idx(j,0),idx(j,1)]))
  for j in range(L-1):
    for b in (0,1): E.add(frozenset([idx(j,b),idx(j+1,b)]))
  for b in (0,1): E.add(frozenset([idx(L-1,b),idx(0,b^1)]))
  N={v:[u for e in E if v in e for u in e if u!=v] for v in range(2*L)}
  psi={}
  for s in itertools.product('0AB',repeat=L):
    m=np.eye(2,dtype=complex)
    for x in s: m=m@M[x]
    if d: m=m@J
    c=np.trace(m)
    if abs(c)<1e-12: continue
    occ=set()
    for j,x in enumerate(s):
      if x=='A': occ.add(idx(j,j%2))
      if x=='B': occ.add(idx(j,1-j%2))
    # legality
    for e in E:
      if e<=occ: raise Exception('illegal',L,s)
    psi[frozenset(occ)]=psi.get(frozenset(occ),0)+c
  out={}
  for occ,c in psi.items():
    for v in range(2*L):
      if any(u in occ for u in N[v]): continue
      new=occ^{v}
      out[new]=out.get(new,0)+c
  r=max([abs(x) for x in out.values()]+[0]); n=sum(abs(x)**2 for x in psi.values())
  occ_mean=sum(abs(c)**2*len(o) for o,c in psi.items())/n/(2*L)
  print(L,r,n,3**L-(-1)**L,occ_mean,(3**(L-1)-(-1)**L)/(3**L-(-1)**L))
