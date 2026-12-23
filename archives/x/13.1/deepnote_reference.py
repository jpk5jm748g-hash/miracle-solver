import numpy as np
from scipy.linalg import expm
import json
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1.,-1.]).astype(complex)
A=.7*X
B=1.1*Z
T=1.
C=lambda a,b:a@b-b@a
norm=lambda a:float(np.linalg.norm(a,2))
U=expm(-1j*T*(A+B))
rows=[]
for r in [1,2,4,8,16,32,64]:
    h=T/r
    L=np.linalg.matrix_power(expm(-1j*h*A)@expm(-1j*h*B),r)
    S=np.linalg.matrix_power(expm(-1j*h*A/2)@expm(-1j*h*B)@expm(-1j*h*A/2),r)
    b1=T*T*norm(C(A,B))/(2*r)
    b2=T**3*(norm(C(A,C(A,B)))/24+norm(C(B,C(A,B)))/12)/r**2
    rows.append([r,norm(L-U),b1,norm(S-U),b2])
    assert rows[-1][1]<=b1+1e-12 and rows[-1][3]<=b2+1e-12
print(json.dumps(rows))
