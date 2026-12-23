def qrng_r01_external():
    import numpy as np
    from fractions import Fraction as F
    from math import sqrt, log2, ceil, exp
    from itertools import product
    from scipy.optimize import linprog
    from scipy.linalg import eigvalsh
    Z=np.diag([1.,-1.]); X=np.array([[0.,1.],[1.,0.]])
    bell=np.array([1.,0.,0.,1.])/sqrt(2)
    B0=(Z+X)/sqrt(2); B1=(Z-X)/sqrt(2)
    C=np.kron(Z,B0+B1)+np.kron(X,B0-B1)
    s=float(bell@C@bell); assert abs(s-2*sqrt(2))<1e-12
    assert abs(max(eigvalsh(C))-2*sqrt(2))<1e-12
    loc=[a0*(b0+b1)+a1*(b0-b1) for a0,a1,b0,b1 in product([-1,1],repeat=4)]
    assert max(loc)==2 and min(loc)==-2
    r=F(17,40); s0=F(27,10); p0=(1+r)/2; u=1-p0
    b=F(10,7)*(u+u*u/2+u**3/3)
    a=F(10,7)*(1+u+u*u)*s0/(8*r)
    assert r*r>=2-s0*s0/4 and b+a*(2-s0)<=0
    grid=np.linspace(2,2*sqrt(2),10001)
    gap=-np.log2((1+np.sqrt(np.maximum(0,2-grid**2/4)))/2)-(float(b)+float(a)*(grid-float(s0)))
    assert gap.min()>=-1e-12
    gamma=F(1,40); w=F(167,200); n=10**10
    slope=8*a/gamma; f=b+a*(8*w-4-s0)
    K=2*(4+ceil(slope))*13*10**5
    k=n*f-K; ell=max(0,k.numerator//k.denominator-80)
    eta=.99; v=.98
    sh=2*sqrt(2)*eta**2*v+2*(1-eta)**2
    h=lambda t: -t*log2(t)-(1-t)*log2(1-t)
    # LP for no-signalling single-output guessing, fixed CHSH.
    ix=list(product(range(2),repeat=4)) # x,y,a,b
    eq=[]; rhs=[]
    for x,y in product(range(2),repeat=2):
        eq.append([int(i==x and j==y) for i,j,c,d in ix]); rhs.append(1)
    for x,c in product(range(2),repeat=2):
        eq.append([int(i==x and a0==c)*(1 if j==0 else -1) for i,j,a0,b0 in ix]);rhs.append(0)
    for y,d in product(range(2),repeat=2):
        eq.append([int(j==y and b0==d)*(1 if i==0 else -1) for i,j,a0,b0 in ix]);rhs.append(0)
    chsh=[(-1)**(i*j+a0+b0) for i,j,a0,b0 in ix]
    obj=[-int(i==0 and j==0 and a0==0) for i,j,a0,b0 in ix]
    lp=[]
    for S in [2.,2.4,2.7,2*sqrt(2),4.]:
        res=linprog(obj,A_eq=np.array(eq+[chsh]),b_eq=np.array(rhs+[S]),bounds=(0,None),method='highs')
        assert res.success and abs(-res.fun-(1.5-S/4))<1e-8
        lp.append([S,-res.fun])
    print({'chsh':s,'local_max':max(loc),'affine_a':str(a),'affine_b':str(b),'min_grid_gap':float(gap.min()),'n':n,'penalty':K,'entropy_floor':k.numerator//k.denominator,'output_bits':ell,'honest_S':sh,'honest_abort_bound_log10':-2*n*float(gamma)**2*((sh+4)/8-float(w))**2/np.log(10),'settings_expected_bits_per_round':h(float(gamma))+2*float(gamma),'NS_LP':lp})
qrng_r01_external()

def qrng_r01_short_seed_external():
    from fractions import Fraction as F
    from math import log2, ceil
    n=10**10; p=F(13,500)
    # Exact support exponent bound: log2(1/p)<16/3 and 1/ln(2)<3/2
    assert (1/p)**3<2**16
    assert p*F(16,3)+p*F(3,2)+2*p<F(23,100)
    assert 2**34>n+1
    L=2300000128; M=3194628000; D=20000000
    assert 2*(1+35+64+80)==360
    assert 66*512**2<D
    assert M+294<3194629197
    assert L-(23*n//100+34)==94
    assert M-L-D==874627872
    print({'n':n,'settings_seed_bits':L,'extractor_seed_cap_bits':D,'output_bits':M,'net_bits':M-L-D,'support_exponent_upper':23*n//100+34,'extractor_seed_bound':66*512**2,'arithmetic':'exact integer/rational','scope':'resource ledger only; no production extraction'})
qrng_r01_short_seed_external()
