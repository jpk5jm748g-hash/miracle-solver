from fractions import Fraction as F
from pathlib import Path
import csv
p=Path(__file__).parent
rows=[]
for den in [2,4,8,16,32,64,128,256,1024]:
    eps=F(1,den); j=1/(5-2*eps); u1=(2-eps)*j; u0=u1+j
    assert u0+eps*j == (1-eps)*(u0-eps*j)+eps
    assert u1-eps*j == (1-eps)*(u1+eps*j)
    assert j-F(1,5)==2*eps/(5*(5-2*eps))
    rows.append([str(eps),str(j),str(j-F(1,5)),float(j)])
with open(p/'contact_v8.csv','w') as f:
    w=csv.writer(f);w.writerow(['epsilon','exact_flux','exact_flux_error','decimal_flux']);w.writerows(rows)
print('PASS:',len(rows),'rational slab contact solutions, both traces and flux error')
