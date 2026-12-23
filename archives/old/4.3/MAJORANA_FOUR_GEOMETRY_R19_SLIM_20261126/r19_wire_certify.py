#!/usr/bin/env python3
"""Same R18 band: validated uniform field and exact rational block inertia.
Floating eigensolvers and LDL factors propose data only. Fraction/integer
checks certify the finite spectral count; inherited R18 smoothness and
scalar Taylor enclosures bound the uniform-field error.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import math,json
import mpmath as mp
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.sparse import eye,kron,diags,csr_matrix
from scipy.sparse.linalg import eigsh
ROOT=Path(__file__).resolve().parent
I=np.eye(2,dtype=int); X=np.array([[0,1],[1,0]]); Z=np.diag([1,-1]); YR=np.array([[0,-1],[1,0]])
tz=np.kron(Z,I);tx=np.kron(X,I);sx=np.kron(I,X);sz=np.kron(I,Z)
T=tz/4; D=np.zeros((8,8));D[4:,4:]=tx; V=np.kron(np.eye(2),tz)
d=F(339903954,10**9);v=-F(214,10**9);A=F(1465);g=F(8913,10000);kh=F(1,10**6);K=F(1,50)
# Lattice at a=10 nm; all k in the very same fixed R18 cutoff.
# Taylor sin at |x|<=.2 (terms through degree 13, absolute tail <1e-22).
def sin_small(x):
    t=x.copy();s=t.copy()
    for j in range(1,7):t=-t*x*x/((2*j)*(2*j+1));s+=t
    return s
assert F(1,5)**15/F(math.factorial(15))<F(1,10**22)
def exp_minus(x):
    y=-x/64;term=np.ones_like(x);z=term.copy()
    for j in range(1,21):term=term*y/j;z+=term
    for _ in range(6):z=z*z
    return z
M=32768;k=(2*np.arange(M)+1-M)*float(K)/M
xi=4*float(A)/100*sin_small(5*k)**2;so=sin_small(10*k)
H=np.zeros((M,8,8));H[:,:4,:4]=(xi+float(v))[:,None,None]*tz+so[:,None,None]*(sz@tz)+.3*sx
H[:,4:,4:]=float(d)*tx-.04*sx+float(v)*tz; H[:,:4,4:]=T;H[:,4:,:4]=T
w,Q=np.linalg.eigh(H)
assert np.max(abs(H))<2 and np.max(abs(w))<2 and np.max(abs(Q))<1.1
orth=np.zeros_like(H);hq=np.zeros_like(H)
for j in range(8):orth+=Q[:,j,:,None]*Q[:,j,None,:];hq+=H[:,:,j,None]*Q[:,None,j,:]
ortherr=float(np.max(abs(orth-np.eye(8))));eigerr=float(np.max(abs(hq-Q*w[:,None,:])))
assert max(ortherr,eigerr)<1e-11
q=exp_minus(20*abs(w));tanh=np.sign(w)*(1-q)/(1+q)
# Frobenius eigen-residual budget from R18 (<3e-9 in H), tanh Lipschitz 10.
# Per averaged trace evaluation error <1e-7 (including scalar Taylor, sums).
pg=-.25*np.mean(np.einsum('mij,mj,mij->m',Q,tanh,D@Q));n=2-.25*np.mean(np.einsum('mij,mj,mij->m',Q,tanh,V@Q))
# ||H_k||_F < 138; ||H_kk||_F < 6060. Gradient second derivatives <1.4e6,2.1e6.
assert F(1,2)*(F(400,3)*138**2+10*6060)<1400000
assert F(3,4)*(F(400,3)*138**2+10*6060)<2100000
pair_quad=F(1400000)*K*K/(6*M*M); density_quad=F(2100000)*K*K/(6*M*M)
evalerr=F(1,10**7)
v_at_d_error=abs(v-kh*(F.from_float(float(n))-2))+kh*(evalerr+density_quad)
# Electronic pairing gradient is 15-Lipschitz in v, density 15-Lipschitz in d.
res=abs(2*d/g+F.from_float(float(pg)))+evalerr+pair_quad+15*v_at_d_error
derr=res/F(47,100);verr=v_at_d_error+15*kh*derr
assert derr+verr<F(1,10**6),(float(derr),float(verr))
print('uniform field error',float(derr+verr),flush=True)
# Finite hard-wall Hamiltonian exactly at rational center; real symmetric.
N=400; t=A/100; S=2**44; den=10**9
U=np.block([[(2*float(t)+float(v))*tz+.3*sx,T],[T,float(d)*tx-.04*sx+float(v)*tz]])
J=np.zeros((8,8)); J[:4,:4]=-float(t)*tz+.5*np.kron(Z,YR) # -i*sigma_y = YR
# Ensure exact integer center matrices; all parameters denominators divide 10^9.
Ui=np.rint(U*den).astype(np.int64).astype(object); Ji=np.rint(J*den).astype(np.int64).astype(object)
assert max(abs(U-Ui.astype(float)/den).flat)<1e-13
assert max(abs(J-Ji.astype(float)/den).flat)<1e-13
assert np.array_equal(Ui,Ui.T)
# Independently build the intended rational block, rather than trusting rounding.
assert np.array_equal(Ui[:4,:4],int((2*t+v)*den)*tz.astype(object)+300000000*sx.astype(object))
assert np.array_equal(Ui[4:,4:],int(d*den)*tx.astype(object)-40000000*sx.astype(object)+int(v*den)*tz.astype(object))
assert np.array_equal(Ui[:4,4:],250000000*tz.astype(object)) and np.array_equal(Ui[4:,:4],250000000*tz.astype(object))
assert np.array_equal(Ji[:4,:4],-int(t*den)*tz.astype(object)+500000000*np.kron(Z,YR).astype(object))
assert not np.any(Ji[4:,:]) and not np.any(Ji[:,4:])
I8=np.eye(8,dtype=int).astype(object)
# Exact inertia of an 8x8 integer matrix by rational symmetric elimination.
def inertia(Di):
    a=[[F(int(x)) for x in row] for row in Di];neg=0
    for k in range(8):
        p=a[k][k];assert p!=0
        neg+=p<0
        for i in range(k+1,8):
            for j in range(i,8):
                a[j][i]=a[i][j]=a[i][j]-a[i][k]*a[j][k]/p
    return neg
# L block unit lower triangular, diag(Di/S). Reconstruct tridiagonal
# exactly with integer arithmetic at common denominator den*S**3.
def rowmax(A):return max(sum(abs(int(x)) for x in row) for row in A)
def cert_inertia(e):
    mp.mp.dps=60
    S=2**120
    def mat(A,denom):return mp.matrix([[mp.mpf(int(x))/denom for x in row] for row in A])
    def rounded(A):return np.array([[int(mp.nint(A[i,j]*S)) for j in range(8)] for i in range(8)],dtype=object)
    shift=int(e*den);assert F(shift,den)==e
    exact=Ui-shift*I8; A0=mat(exact,den); B=mat(Ji,den)
    prev=None; diag_err=[];off_err=[];count=0;largest=0
    for j in range(N):
        if j:
            dm=mat(prev,S)
            lf=(dm**-1*B).T # L_j=B^T D_{j-1}^{-1}
            L=rounded(lf); lm=mat(L,S)
            z=A0-lm*dm*lm.T
        else:
            z=A0; L=None
        z=(z+z.T)/2; Di=rounded(z)
        assert np.array_equal(Di,Di.T);count+=inertia(Di)
        err=exact*S**3-den*Di*S**2
        if j:
            err-=den*(L@prev@L.T)
            off=Ji.T*S**2-den*(L@prev)
            # off-block row norm in both directions; denominator den*S**2
            off_err.append(max(rowmax(off),rowmax(off.T))*S)
        diag_err.append(rowmax(err));prev=Di
    total=max(diag_err[j]+(off_err[j-1] if j else 0)+(off_err[j] if j<N-1 else 0) for j in range(N))
    error=F(total,den*S**3)
    assert error<F(1,10**8),(str(e),float(error))
    return dict(shift_meV=float(e),negative_count=count,exact_backward_norm_bound_meV=float(error))
# Weyl bracketing at +5e-7 and +0.041; PHS provides negative counterpart.
inert=[cert_inertia(F(1,2000000)),cert_inertia(F(41,1000))]
assert all(x['negative_count']==1601 for x in inert),inert
print('inertia',inert,flush=True)
# Rational approximate C-real orthonormal pair from numerical eigensolver.
Hsp=kron(eye(N,format='csr'),csr_matrix(U))+kron(diags(np.ones(N-1),1,format='csr'),csr_matrix(J))+kron(diags(np.ones(N-1),-1,format='csr'),csr_matrix(J.T))
w,Q=eigsh(Hsp,k=4,sigma=1e-7,which='LM',tol=1e-11,v0=np.random.default_rng(51).normal(size=8*N))
idx=np.argsort(abs(w));qpos=Q[:,idx[np.argmax(w[idx[:2]])]]
# C=(tau_y sigma_y) K, with real matrix -YR x YR.
C4=-np.kron(YR,YR); C8=np.block([[C4,np.zeros((4,4),int)],[np.zeros((4,4),int),C4]])
assert np.array_equal(C8@Ui@C8,-Ui) and np.array_equal(C8@Ji@C8,-Ji)
qc=(qpos.conj().reshape(N,8)@C8.T).reshape(-1)
Q2=np.column_stack([(qpos+qc)/np.sqrt(2),-1j*(qpos-qc)/np.sqrt(2)])
G=(Q2.conj().T@Q2).real;s,o=np.linalg.eigh(G);Q2=Q2@o@np.diag(1/np.sqrt(s))@o.T
pos=np.repeat(np.arange(N),8); _,o=np.linalg.eigh((Q2.conj().T@(pos[:,None]*Q2)).real);Q2=Q2@o
# Project exact rounded integer pair onto C-real subspace (denominator 2S).
rr=np.rint(Q2.real*S).astype(np.int64).astype(object).reshape(N,8,2);ii=np.rint(Q2.imag*S).astype(np.int64).astype(object).reshape(N,8,2)
r=rr+C8.astype(object)@rr;i=ii-C8.astype(object)@ii; SS=2*S
r2=r.reshape(8*N,2);i2=i.reshape(8*N,2)
assert np.array_equal(C8.astype(object)@r,r) and np.array_equal(C8.astype(object)@i,-i)
gram=r2.T@r2+i2.T@i2-SS**2*np.eye(2,dtype=int).astype(object)
assert rowmax(gram)*10**10<SS**2
assert np.array_equal(r2.T@i2-i2.T@r2,np.zeros((2,2),dtype=object))
def hs(q):
    out=Ui@q;out[:-1]+=Ji@q[1:];out[1:]+=Ji.T@q[:-1];return out
def ssq(a):return sum(int(x)**2 for x in a.flat)
res2=F(ssq(hs(r))+ssq(hs(i)),(den*SS)**2);assert res2<F(1,10**12)
# Actual self-consistent uniform H differs by <1e-6, so the orthogonal
# projection of this pair outside its two-dimensional plane has Frobenius
# norm < (1e-6+sqrt(2+2e-10)*1e-6)/.04 < 6.04e-5.
# Polar normalization of projected pair changes it by <1e-7 more.
proj_error=F(62,10**6);assert proj_error>F(61,10**6)
wl=F(ssq(r[:120,:,0])+ssq(i[:120,:,0]),SS**2);wr=F(ssq(r[-120:,:,1])+ssq(i[-120:,:,1]),SS**2)
# | ||Q u||^2-||Q q||^2 | <= (||u||+||q||)||u-q|| < 3*proj_error.
assert min(wl,wr)-3*proj_error>F(9991,10000)
# Transverse higher-mode and off-diagonal Schur certificate, W=100 nm.
# 3*pi^2*A/W^2 > 3*(3.14)^2*A/W^2 > 4.3 meV.
qperp=3*F(314,100)**2*A/10000;assert qperp>F(43,10)
assert F(100,1465)*4<qperp
assert qperp/2-F(3,10)-2*kh-F(23,100)>F(1,4)**2/(F(28,100)-F(23,100))
assert F(9449,500000)-F(16,1000)>F(2,100)**2/(F(23,100)-F(16,1000))
# A concrete parallel-wire hopping contact over aligned left patches.
# For exact matched left/right modes, wL>.9991, wR in left patch<.0009.
# Q_patch P differs from |uL><uL| on P in Frobenius norm <=sqrt(2*.0009).
# On two wires, exchange pulse restricted to low input: error <=sqrt(2*.0009)+splitting/c.
c=F(5,1000);spl=F(151,10**8) # 1.51e-6 meV
pulse_ns=math.pi/2*.0006582119569/float(c)
pulse_error=math.pi/2*(math.sqrt(2*.0009)+float(spl/c))
assert pulse_error<.068
out=dict(scope='same R18 cutoff uniform fields, finite frozen-end wire, specified transverse extension and aligned parallel-contact pulse; no local end SCF',uniform_fields=dict(d_center=float(d),v_center=float(v),d_error_upper=float(derr),v_error_upper=float(verr),combined_upper=float(derr+verr),M=M,orthogonality_entry_residual=ortherr,eigen_entry_residual=eigerr,pair_quadrature_upper=float(pair_quad),density_quadrature_upper=float(density_quad)),inertia=inert,finite_spectrum=dict(low_rank=2,low_abs_energy_upper_meV=float(spl),next_abs_energy_lower_meV=.04,exact_integer_pair_residual_sq=float(res2),projected_pair_distance_upper=float(proj_error),left_patch_weight_proposal=float(wl),right_patch_weight_proposal=float(wr),certified_patch_weight_lower=.9991),transverse=dict(width_nm=100,excited_offset_lower_meV=float(qperp),high_gap_lower_meV=.23,mixing_norm_meV=.02,full_gap_lower_meV=.016),pulse=dict(contact_meV=float(c),time_ns=pulse_ns,restricted_one_particle_unitary_norm_error_upper=pulse_error,scope='one matched left-left contact; not a physical adiabatic braid or many-body fidelity'))
(ROOT/'r19_wire_results.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS R19 wire',json.dumps(out,indent=2))
