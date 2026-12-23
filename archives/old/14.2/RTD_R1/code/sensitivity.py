import numpy as np
from selfconsistent import solve,BASE
rows=[]
for b,w,T in [(1.5,5,250),(1.5,5,300),(1.5,5,350),(1.4,5,300),(1.6,5,300),(1.5,4.8,300),(1.5,5.2,300)]:
    vs=np.linspace(.12,.34,12); prev=None; ii=[]
    for v in vs:
        i,prev,*_=solve(v,dx=.1,de=.00035,b=b,w=w,temp=T,initial=prev);ii.append(i)
    rows.append([b,w,T,vs[np.argmax(ii)],max(ii),min(np.diff(ii)/np.diff(vs))])
np.savetxt(BASE/'data/sensitivity.csv',rows,delimiter=',',header='barrier_nm,well_nm,T_K,sampled_peak_V,sampled_peak_A,min_secant_S',comments='')
print(np.array(rows))
