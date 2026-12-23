"""R02: exact-integer propagator grid, confidence intervals, joint design/control.
All inputs dimensionless; synthetic calibration only. No hardware calibration.
Run from anywhere. Integer arithmetic is exact within checked int64 bounds.
"""
import numpy as np, math, csv, json, pathlib
from fractions import Fraction as Q
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path(__file__).resolve().parents[1]; D=ROOT/'data'; GDIR=ROOT/'figures'
S=2**28; QG=2**24; N=200; T=2; WMIN=Q(1,4); WMAX=Q(5,4); PI=Q(3141592653589793,10**15); K=14; SCALE=32
# |pi-PI| < 3e-16 (e.g. Machin arctan alternating series). Verify exactly.
def atan_bounds(q,k):
    s=sum(((-1)**j*q**(2*j+1)/Q(2*j+1) for j in range(k)),Q(0)); t=s+(-1)**k*q**(2*k+1)/Q(2*k+1); return min(s,t),max(s,t)
a,b=atan_bounds(Q(1,5),30); c,d=atan_bounds(Q(1,239),12)
assert max(abs(16*a-4*d-PI),abs(16*b-4*c-PI))<Q(3,10**16)
I=np.eye(2,dtype=int); X=np.array([[0,1],[1,0]]); Z=np.diag([1,-1]); P=np.diag([0,1]); A=np.array([[0,1],[0,0]]); kron=np.kron
# H0 and drive G in hundredths. All exact rational, no RWA error claimed for hardware.
L=np.array([[0,100,0],[0,0,140],[0,0,0]]); I3=np.eye(3,dtype=int)
models={
 'superconducting':(kron(np.diag([0,0,-200]),I)+kron(I3,45*P)+ (kron(L,A.T)+kron(L.T,A))*18//100,kron((L+L.T)//2,I),3),
 'atomic':(30*kron(I,P)+35*kron(Z,Z)+15*(kron(A,A.T)+kron(A.T,A)),50*kron(X,I),2),
 'solid_spin':(35*kron(I,X)+50*kron(Z,Z)+12*kron(X,X),50*kron(X,I),2)}
# Note integer floor in the transmon coupling defines the explicit rational model (positive elements).
def mul(A,B,k=1):
    ar,ai=A; br,bi=B
    for v in (ar,ai,br,bi): assert np.max(np.abs(v))<=2*S
    n=ar.shape[-1]; assert 2*n*(2*S)**2 < 2**63
    return ((ar@br-ai@bi)//(S*k),(ar@bi+ai@br)//(S*k))
def exp_fixed(H,G,times,area=Q(0)):
    # K=t H/100+area G/100, batched exact rational floor of -iK/32.
    n=H.shape[0]; times=list(times); den=math.lcm(*(t.denominator for t in times),area.denominator)
    # Python ints for products: no intermediate overflow before conversion.
    nums=np.array([int(t*den) for t in times],dtype=object)
    numerator=nums[:,None,None]*H.astype(object)+int(area*den)*G.astype(object)
    ai=np.asarray((-numerator*S)//(100*den*SCALE),dtype=np.int64); ar=np.zeros_like(ai)
    eye=np.broadcast_to(np.eye(n,dtype=np.int64)*S,ai.shape).copy(); zero=np.zeros_like(eye)
    term=(eye,zero); out=(eye.copy(),zero.copy())
    for k in range(1,K+1):
        term=mul(term,(ar,ai),k); out=(out[0]+term[0],out[1]+term[1])
    for _ in range(5): out=mul(out,out)
    return out
# Exact rational norm-error ledger (operator norm, deliberately conservative).
def error(n):
    delta=Q(2*n,S); da=delta+Q(1,10**14); e=Q(0); E=Q(0)
    for k in range(1,K+1):
        e=(Q(51,100)*e+da*Q(1,2)**(k-1)/math.factorial(k-1))/k+delta; E+=e
    E+=Q(1,10**16)
    # round outward to rational 1e-15 per square, preventing denominator explosion
    def up(x): return Q(math.ceil(x*10**15),10**15)
    E=up(E)
    for _ in range(5): E=up(2*E+E*E+delta)
    E3=up((1+E)**3-1+delta*(2+E))
    return E,E3,up(2*E+E*E),up(2*E3+E3*E3)
def fidelity(U,ds):
    # Pure environment branch, computational-subspace target X; leakage penalized.
    ar,ai=U; result=[]
    for e in (0,1):
        r=ar[:,2:4,e]+ar[:,0:2,2+e]; im=ai[:,2:4,e]+ai[:,0:2,2+e]
        assert np.max(abs(r))<= 4*S and np.max(abs(im))<=4*S
        # Actual near-unitary sums are <=2.001 S; check safe exact integer arithmetic.
        assert max(np.max(abs(r)),np.max(abs(im))) <= 3*S
        num=np.sum(r*r+im*im,axis=1); assert np.all(num>=0)
        result.append(num)
    return np.stack(result,axis=-1)
def grid(H,G,ds):
    n=len(H); M=Q(int(np.max(np.sum(abs(H),axis=1))),100); B=Q(int(np.max(np.sum(abs(G),axis=1))),100)
    assert max(T*M,WMAX*M+(PI+Q(3,10**16))*B)<=SCALE/2
    fs=[]
    for j in range(N+1):
        w=WMIN+(WMAX-WMIN)*Q(j,N); ts=[(T-w)*Q(i,N) for i in range(N+1)]
        free=exp_fixed(H,G,ts); pulse=exp_fixed(H,G,[w],PI)
        U=mul((free[0][::-1],free[1][::-1]),mul(pulse,free)); fs.append(fidelity(U,ds))
    return np.array(fs),M,B
# calibration with simple computational or +/- X/Y pure qubit input/effect (embedded in ds).
V=[np.array([1,0]),np.array([0,1]),np.array([1,1])/np.sqrt(2),np.array([1,1j])/np.sqrt(2)]
def calibrate(H,G,ds,err,seed):
    rng=np.random.default_rng(seed); settings=[]
    for t in [Q(1,2),Q(1),Q(3,2),Q(2),Q(3),Q(4)]:
        # bound exponent norm for all calibration times too
        assert t*Q(int(np.max(np.sum(abs(H),axis=1))),100)<=SCALE/2
        rr,ii=exp_fixed(H,G,[t]); U=(rr[0]+1j*ii[0])/S; Utrue=expm(-1j*float(t)*H/100)
        for j,v in enumerate(V):
            vin=np.pad(v,(0,ds-2));
            for k,z in enumerate(V):
                zout=np.pad(z,(0,ds-2));
                def pp(U): return [float(np.sum(abs(zout.conj()@ (U@np.kron(vin,I[:,e])).reshape(ds,2))**2)) for e in (0,1)]
                p=pp(U); pt=pp(Utrue); assert max(abs(np.array(p)-pt))<=float(err)+1e-12
                # Exact rational projector contraction using unnormalized Gaussian integers.
                vecs=[([1,0],[0,0],1),([0,1],[0,0],1),([1,1],[0,0],2),([1,0],[0,1],2)]
                vr,vi,vden=vecs[j]; zr,zi,zden=vecs[k]; ppq=[]
                for e in (0,1):
                    total=0
                    for f in (0,1):
                        re=im=0
                        for a in (0,1):
                            for b in (0,1):
                                u=complex(int(rr[0,2*a+f,2*b+e]),int(ii[0,2*a+f,2*b+e]))
                                z=complex(zr[a],-zi[a])*u*complex(vr[b],vi[b])
                                # All intermediate components are exactly represented integers < 2**53.
                                re+=int(z.real); im+=int(z.imag)
                        total+=re*re+im*im
                    ppq.append(Q(total,S*S*vden*zden))
                settings.append((abs(ppq[1]-ppq[0]),str(t),j,k,ppq,pt))
    settings.sort(key=lambda x:x[0],reverse=True)
    # Top 3 distinct settings chosen before counts. All 9 experiments generated independently.
    rows=[]
    for i,(_,t,j,k,p,pt) in enumerate(settings[:3]):
        for shots in (1000,4000,16000):
            true=.35; count=int(rng.binomial(shots,(1-true)*pt[0]+true*pt[1])); ph=Q(count,shots)
            # Hoeffding with log(2*27/.05)<8. Exact rational outward radius.
            r=Q(math.isqrt((4*10**12+shots-1)//shots)+1,10**6); assert r*r>=Q(4,shots)
            # Exact rational branch probabilities of the integer propagator.
            p0,p1=p
            pad=r+err; lo=(ph-pad-p0)/(p1-p0); hi=(ph+pad-p0)/(p1-p0)
            lo,hi=max(Q(0),min(lo,hi)),min(Q(1),max(lo,hi)); assert lo<=hi
            lo,hi=Q(math.floor(lo*QG),QG),Q(math.ceil(hi*QG),QG)
            rows.append(dict(setting=i,time=t,preparation=j,effect=k,shots=shots,count=count,p0=float(p0),p1=float(p1),radius=float(pad),lo=float(lo),hi=float(hi),true_covered=lo<=Q(35,100)<=hi))
    return rows
LAM=Q(1,500); MU=Q(1,1000000); NU=Q(2,25)
def select(nums,M,ef,designs):
    # Exact integer score bounds in units 1/QG. No floating-point LP or eigensolver in certificate.
    ws=[WMIN+(WMAX-WMIN)*Q(j,N) for j in range(N+1)]
    pi_lo=PI-Q(3,10**16); pi_hi=PI+Q(3,10**16)
    clo=np.array([math.floor(LAM*pi_lo*pi_lo/w*QG) for w in ws])[:,None]
    chi=np.array([math.ceil(LAM*pi_hi*pi_hi/w*QG) for w in ws])[:,None]
    Bx=4*(2*T*M)**2; Bw=4*(2*M)**2+2*LAM*pi_hi*pi_hi/WMIN**3
    rem=Bx/(8*N*N)+Bw*(WMAX-WMIN)**2/(8*N*N); R=math.ceil(rem*QG); E=math.ceil(ef*QG)
    divisor=4*S*S//QG; fl=nums//divisor; fu=(nums+divisor-1)//divisor
    def corners(a): return np.maximum.reduce([a[:-1,:-1],a[1:,:-1],a[:-1,1:],a[1:,1:]])
    def weighted(f,p,up):
        v=(QG-p)*f[:,:,0]+p*f[:,:,1]
        return (v+(QG-1 if up else 0))//QG
    for r in designs:
        p,q=round(r['lo']*QG),round(r['hi']*QG) # stored binary fractions, exact
        a,b=weighted(fl,p,False),weighted(fl,q,False); f=np.minimum(a,b)
        aa,bb=weighted(fu,p,True),weighted(fu,q,True)
        base=MU*r['shots']+NU*Q(q-p,QG); bl=math.floor(base*QG); bh=math.ceil(base*QG)
        score=f-chi-bh-E; j,i=np.unravel_index(np.argmax(score),score.shape)
        upper=int(np.max(np.minimum(corners(aa-clo-bl),corners(bb-clo-bl))))+R+E
        r.update(x_index=int(i),width_index=int(j),center_fraction=i/N,width=float(ws[j]),robust_F_lower=(int(f[j,i])-E)/QG,robust_F_upper=(int(min(aa[j,i],bb[j,i]))+E)/QG,objective_lower=int(score[j,i])/QG,objective_upper=upper/QG,grid_rem=float(rem),energy_proxy=float(PI*PI/ws[j]),objective_lower_integer=int(score[j,i]),objective_upper_integer=upper,certificate_scale=QG)
    best=max(designs,key=lambda r:r['objective_lower_integer']); ub=max(r['objective_upper_integer'] for r in designs)/QG
    return best,ub,float(rem)
summary={}; allrows=[]; rng=np.random.default_rng(2048)
for k,(name,(H,G,ds)) in enumerate(models.items()):
    E,E3,em,ef=error(len(H)); print(name,'propagator bounds',float(E),float(E3),flush=True)
    nums,M,B=grid(H,G,ds); designs=calibrate(H,G,ds,em,20261126+k); best,ub,rem=select(nums,M,ef,designs); fs=nums.astype(np.float64)/(4*S*S)
    x=best['center_fraction']; w=best['width']; U=expm(-1j*(T-w)*(1-x)*H/100)@expm(-1j*(w*H+math.pi*G)/100)@expm(-1j*(T-w)*x*H/100)
    exact_num=[]
    for e in (0,1): exact_num.append(float(np.sum(abs(U[2:4,e]+U[0:2,2+e])**2)/4))
    gridv=fs[best['width_index'],best['x_index']]; assert max(abs(gridv-exact_num))<=float(ef)+1e-12
    true_F=.65*exact_num[0]+.35*exact_num[1]; vN=20000; vc=int(rng.binomial(vN,true_F)); vlow=max(0,vc/vN-math.sqrt(4/vN))
    # Independent no-drive identity baseline (not the target X gate).
    s=dict(best=best,global_upper=ub,global_gap=ub-best['objective_lower'],norm_H=float(M),norm_G=float(B),exp_error=float(E),full_U_error=float(E3),fidelity_error=float(ef),calibration_error=float(em),validation_shots=vN,validation_count=vc,validation_lower=vlow,true_F=true_F,model_H_hundredths=H.tolist(),model_G_hundredths=G.tolist(),all_confidence_intervals_cover_truth=all(r['true_covered'] for r in designs),total_design_shots=sum(r['shots'] for r in designs))
    summary[name]=s; allrows.extend([dict(platform=name,**r) for r in designs]); np.savez_compressed(D/f'r02_grid_{name}.npz',F=fs,F_numerator=nums,F_denominator=4*S*S,width=np.linspace(.25,1.25,N+1),center_fraction=np.linspace(0,1,N+1)); print(name,json.dumps(s),flush=True)
    p,q=best['lo'],best['hi']; robust=np.minimum((1-p)*fs[:,:,0]+p*fs[:,:,1],(1-q)*fs[:,:,0]+q*fs[:,:,1]); fig,ax=plt.subplots(figsize=(5.5,3.3)); im=ax.imshow(robust,origin='lower',extent=[0,1,.25,1.25],aspect='auto'); ax.plot(x,w,'wo',markeredgecolor='black'); ax.set(xlabel='Fraction of free time before pulse',ylabel='Pulse width',title=name.replace('_',' ').title()); fig.colorbar(im,ax=ax,label='Worst-case entanglement fidelity'); fig.tight_layout(); fig.savefig(GDIR/f'r02_{name}.pdf'); plt.close(fig)
with (D/'r02_designs.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=list(allrows[0])); wr.writeheader(); wr.writerows(allrows)
(D/'r02_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
