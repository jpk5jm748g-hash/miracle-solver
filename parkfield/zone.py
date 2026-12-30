"""Benchmark layers with a slow fault zone: |y|<150 m, down to 7 km, shear speed -30 %, compressional speed -15 % (after Li, Vidale and Cochran 2004, widened to two cells)."""
import numpy as np
near=np.loadtxt('near.txt');far=np.loadtxt('far.txt');X=np.arange(-40,33.01,1.);Y=.075+.15*np.arange(-134,114);Z=np.arange(0,26,.1)
def pr(t): return t[np.minimum(np.searchsorted(t[:,0],Z+1e-9,side='right'),len(t)-1)]
A=np.zeros((3,len(X),len(Y),len(Z)),'f4')
for j,y in enumerate(Y):
    p=pr(far if y>0 else near);f=(abs(y)<.15)*(Z<7.);A[0,:,j]=p[:,3]/1000;A[1,:,j]=p[:,1]*(1-.15*f);A[2,:,j]=p[:,2]*(1-.30*f)
print('min vs',A[2].min(),'min vp/vs',(A[1]/A[2]).min())
with open('medium_zone.bin','wb') as g: np.array(A.shape[1:],'i4').tofile(g);np.array([X[0],Y[0],Z[0],1.,.15,.1]).tofile(g);A.tofile(g)
