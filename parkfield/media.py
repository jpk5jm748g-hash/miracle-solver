"""Sample a UCVM model on the grid of the Parkfield calculation. x along strike (azimuth 139.75), y to the north-east, origin at the epicentre of the benchmark."""
import numpy as np,subprocess,sys
la0,lo0,az=35.8187,-120.3713,np.radians(139.75);X=np.arange(-40,33.01,.5);Y=np.arange(-20,17.01,.5);Z=np.arange(0,26.01,.25)
if sys.argv[1]=='points':
    with open('pts.txt','w') as f:
        for x in X:
            for y in Y:
                e=x*np.sin(az)-y*np.cos(az);n=x*np.cos(az)+y*np.sin(az);la=la0+n/110.95;lo=lo0+e/(111.32*np.cos(np.radians(la0)))
                for z in Z: f.write('%.5f %.5f %.1f\n'%(lo,la,z*1e3))
else:
    R=[]
    for l in open('out.txt'):
        w=l.split()
        if len(w)>10:
            try: R.append([float(q) for q in w[:3]]+[float(q) for q in w[-3:]]) # vp vs rho of the combined value
            except ValueError: pass
    R=np.array(R);print(R.shape,len(X)*len(Y)*len(Z));A=R[:,3:].reshape(len(X),len(Y),len(Z),3)
    print('vp vs rho min',A.min((0,1,2)),'max',A.max((0,1,2)))
    for k in(0,2,4,8,12,20,32,60,100): print('depth %.2f km'%Z[k],'vs south-west/fault/north-east at x=-10',A[60,[10,30,38,41,50,60],k,1].round(0).tolist())
    M=np.stack([A[...,2]/1e3,A[...,0]/1e3,A[...,1]/1e3]).astype('f4');M[2]=np.maximum(M[2],1.);M[1]=np.maximum(M[1],1.6*M[2])
    def out(n,M):
        with open(n,'wb') as f: np.array(M.shape[1:],'i4').tofile(f);np.array([X[0],Y[0],Z[0],.5,.5,.25]).tofile(f);M.astype('f4').tofile(f)
    out('medium_cvms.bin',M)
    # second variant: the slow layers of the benchmark profiles above 3 km depth, where the tomography has no resolution
    H=M.copy()
    for t,sel in((np.loadtxt('near.txt'),Y<=0),(np.loadtxt('far.txt'),Y>0)):
        i=np.minimum(np.searchsorted(t[:,0],Z+1e-9,side='right'),len(t)-1)
        for k in np.where(Z<3)[0]:
            v=t[i[k]];slow=(H[2][:,sel,k]>v[2]);J=np.where(sel)[0]
            for c,q in((0,v[3]/1e3),(1,v[1]),(2,v[2])): a=H[c][:,J,k];a[slow]=q;H[c][:,J,k]=a
    out('medium_hybrid.bin',H)
