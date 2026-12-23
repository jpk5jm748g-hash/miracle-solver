#!/usr/bin/env python3
"""R6: half-filled 3D periodic Hubbard + selected normal mode; thermal and field audits.
Floating-point calculations, not interval enclosures; hbar=t_h=1.
Length-two periodic directions retain both distinct physical links.
"""
import argparse,json
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.constants import epsilon_0,c,hbar,e
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import verify_r2 as R2
import verify_r5_control as RC
from verify_mott import pulse

def model(shape,up,dn,U=8,twists=None):
    coords=list(np.ndindex(*shape)); n=len(coords); ix={p:i for i,p in enumerate(coords)}
    twists=np.zeros(len(shape)) if twists is None else np.array(twists)
    states=[(u,d) for u in R2.bits(n,up) for d in R2.bits(n,dn)]; idx={s:i for i,s in enumerate(states)}
    rows=[[] for _ in shape]; cols=[[] for _ in shape]; vals=[[] for _ in shape]
    links=[(ax,src,ix[tuple((p[j]+int(j==ax))%shape[j] for j in range(len(shape)))]) for src,p in enumerate(coords) for ax in range(len(shape))]
    D=[]; S=[]; C=[]; X=[]
    parity=np.array([(-1)**sum(p) for p in coords]); xp=np.array([(-1)**p[0] for p in coords]); phases=np.exp(1j*twists/shape)
    for i,(u,d) in enumerate(states):
        nu=np.array([(u>>j)&1 for j in range(n)]); nd=np.array([(d>>j)&1 for j in range(n)])
        D.append((u&d).bit_count()/n); S.append((parity@(nu-nd)/(2*n))**2); C.append((parity@(nu+nd-1)/n)**2); X.append(xp@(nu+nd-1)/np.sqrt(n))
        for ax,src,dst in links:
            for spin in (0,1):
                v=R2.move(u if spin==0 else d,dst,src)
                if v is None: continue
                b,sgn=v; rows[ax].append(idx[(b,d) if spin==0 else (u,b)]); cols[ax].append(i); vals[ax].append(sgn*phases[ax])
    Ks=[sp.coo_matrix((v,(r,k)),shape=(len(states),)*2).tocsr() for v,r,k in zip(vals,rows,cols)]
    hc=-(Ks[0]+Ks[0].getH()); hs=-1j*(Ks[0]-Ks[0].getH()); Di=np.asarray(D); Hu=sp.diags(U*n*Di,format='csr',dtype=complex)
    Tper=sum((-(k+k.getH()) for k in Ks[1:]),sp.csr_matrix(hc.shape,dtype=complex))
    return dict(shape=shape,n=n,dim=len(states),hc=hc,hs=hs,base=Hu+Tper,Hu=Hu,Tper=Tper,D=Di,S=np.array(S),C=np.array(C),X=np.array(X),states=states,U=U)

def ground(H):
    v0=np.random.default_rng(65).normal(size=H.shape[0]); E,V=eigsh(H,k=1,which='SA',tol=2e-12,v0=v0)
    g=V[:,0]; return float(E[0]),g,float(np.linalg.norm(H@g-E[0]*g))

def with_phonon(m,M,g=.35,Om=1.):
    I=sp.eye(M,format='csr',dtype=complex); Ie=sp.eye(m['dim'],format='csr',dtype=complex)
    b=sp.diags(np.sqrt(np.arange(1,M)),1,shape=(M,M),format='csr',dtype=complex)
    P=sp.kron(Ie,sp.diags(Om*np.arange(M),format='csr'),format='csr'); V=g*sp.kron(sp.diags(m['X']),b+b.getH(),format='csr')
    o={k:sp.kron(m[k],I,format='csr') for k in ('hc','hs','Hu','Tper','base')};o['base']=o['base']+P+V
    for key in ('D','S','C'):o[key]=np.repeat(m[key],M)
    o.update(n=m['n'],dim=m['dim']*M,M=M,e_dim=m['dim'],ph=P,ep=V,X=m['X'],g=g,Om=Om)
    return o

def expval(p,A):return float(np.vdot(p,A@p).real)
def obs(p,a):return float(np.dot(abs(p)**2,a))
def ham(m,a):return m['base']+m['hc']*np.cos(a)+m['hs']*np.sin(a)
def run(m,A=.42,tau=.85,omega=6.112484015,initial=None,tol=2e-9):
    H0=ham(m,0); e0,psi,gres=ground(H0) if initial is None else (expval(initial,H0),initial,None)
    def rhs(t,y):
        a,ad=pulse(t,A,tau,omega); p=y[:-1]; ch=m['hc']@p; sh=m['hs']@p; hv=m['base']@p+np.cos(a)*ch+np.sin(a)*sh
        return np.r_[-1j*hv,complex(ad*np.vdot(p,-np.sin(a)*ch+np.cos(a)*sh).real)]
    t0,t1=-8*tau,8*tau; tt=np.linspace(t0,t1,201)
    sol=solve_ivp(rhs,(t0,t1),np.r_[psi,0j],t_eval=tt,method='DOP853',rtol=tol,atol=tol/100);assert sol.success
    pf=sol.y[:-1,-1]; a0=pulse(t0,A,tau,omega)[0]; af=pulse(t1,A,tau,omega)[0]
    E0=expval(psi,ham(m,a0)); Ef=expval(pf,ham(m,af)); W=sol.y[-1,-1].real
    out=dict(dim=m['dim'],sites=m['n'],A=A,tau=tau,omega=omega,ground_residual=gres,initial_energy=E0,final_energy=Ef,work=float(W),work_per_site=float(W/m['n']),ledger_residual=float(Ef-E0-W),norm_error=float(np.max(abs(np.sum(abs(sol.y[:-1])**2,axis=0)-1))),D_initial=obs(psi,m['D']),D_final=obs(pf,m['D']),S_initial=obs(psi,m['S']),S_final=obs(pf,m['S']),C_initial=obs(psi,m['C']),C_final=obs(pf,m['C']))
    assert abs(out['ledger_residual'])<2e-5 and out['norm_error']<2e-6
    out['delta_kinetic']=expval(pf,m['hc']*np.cos(af)+m['hs']*np.sin(af)+m['Tper'])-expval(psi,m['hc']*np.cos(a0)+m['hs']*np.sin(a0)+m['Tper']);out['delta_U']=expval(pf,m['Hu'])-expval(psi,m['Hu'])
    if 'M' in m:
        M=m['M'];out['M']=M;out['delta_ph']=expval(pf,m['ph'])-expval(psi,m['ph']);out['delta_ep']=expval(pf,m['ep'])-expval(psi,m['ep'])
        top=sol.y[:-1].reshape(m['e_dim'],M,-1)[:,-1,:];leakage=m['g']*np.sqrt(M)*np.linalg.norm(m['X'][:,None]*top,axis=0)
        out['leakage_integral_trapezoid']=float(np.trapezoid(leakage,tt));out['max_top_phonon_probability']=float(np.max(np.sum(abs(top)**2,axis=0)))
        out['partition_residual']=float(Ef-E0-out['delta_kinetic']-out['delta_U']-out['delta_ph']-out['delta_ep'])
    else:out['partition_residual']=float(Ef-E0-out['delta_kinetic']-out['delta_U'])
    assert abs(out['partition_residual'])<2e-7
    return out,psi,pf,tt,np.array([obs(p,m['D']) for p in sol.y[:-1].T])

def charge_gap(shape,U,twists,e0):
    n=int(np.prod(shape)); E=[]
    for up,dn in [(n//2,n//2-1),(n//2+1,n//2)]:
        m=model(shape,up,dn,U,twists); en,_,r=ground(ham(m,0));E.append((en,r))
    return dict(gap=E[0][0]+E[1][0]-2*e0,particle_remove_energy=E[0][0],particle_add_energy=E[1][0],max_eigensolver_residual=max(E[0][1],E[1][1]))

def thermal(out):
    m=RC.matrices(); H=m['Hu']+m['Hc']; E,V=eigh(H); g=m['ground']; J=-m['Hs'];D=m['D'];S=m['S']
    def rhs(t,p):
        a,_=pulse(t,.42,.85,6.112484015); return -1j*(m['Hu']+np.cos(a)*m['Hc']+np.sin(a)*m['Hs'])@p
    pf=solve_ivp(rhs,(-6.8,6.8),g,rtol=2e-12,atol=2e-14,method='DOP853').y[:,-1];pf/=np.linalg.norm(pf)
    assert np.min(np.diff(E))>1e-9
    p=abs(V.conj().T@pf)**2;energy=float(p@E)
    def gibbs(beta):
        x=-beta*E;x-=max(x);x=np.exp(x);return x/x.sum()
    beta=brentq(lambda b:gibbs(b)@E-energy,-100,100);q=gibbs(beta)
    def entropy(x):return -float(np.sum(x[x>0]*np.log(x[x>0])))
    rel=float(np.sum(p[p>0]*(np.log(p[p>0])-np.log(q[p>0]))));td=float(np.sum(abs(p-q))/2)
    weights=abs(V.conj().T@J@V)**2;freq=np.linspace(0,12,241);tau=2.;rows=[]
    for om in freq:
        de=E[:,None]-E[None,:]; f=np.sqrt(2*np.pi)*tau/2*(np.exp(-.5*tau*tau*(de-om)**2)+np.exp(-.5*tau*tau*(de+om)**2))
        def response(z):return float(np.sum(np.tril((z[None,:]-z[:,None])*de*weights*f*f,k=-1)))
        rows.append([om,response(p),response(q)])
    rows=np.array(rows);np.savetxt(out/'r6_thermal_probe.csv',rows,delimiter=',',header='omega,pumped_dephased_work_coefficient,gibbs_work_coefficient',comments='')
    a={'sector_dimension':len(E),'beta':beta,'energy':energy,'gibbs_energy':float(q@E),'trace_distance':td,'relative_entropy':rel,'entropy_difference':entropy(q)-entropy(p),'pinsker_lower_bound':2*td*td,'D_dephased':float(p@np.diag(V.conj().T@D@V).real),'D_gibbs':float(q@np.diag(V.conj().T@D@V).real),'S_dephased':float(p@np.diag(V.conj().T@S@V).real),'S_gibbs':float(q@np.diag(V.conj().T@S@V).real),'min_pumped_probe_work_coefficient':float(rows[:,1].min()),'min_gibbs_probe_work_coefficient':float(rows[:,2].min()),'p':p.tolist(),'q':q.tolist(),'energies':E.tolist()}
    assert abs(rel-a['entropy_difference'])<1e-10 and rel+1e-12>=2*td*td and abs(energy-q@E)<1e-10 and min(rows[:,2])>-1e-10
    fig,ax=plt.subplots(1,2,figsize=(8,3.6));ax[0].plot(E,p,'o-',label='Dephased pump');ax[0].plot(E,q,'s--',label='Energy-matched Gibbs');ax[0].set(xlabel='Energy (t_h)',ylabel='Population');ax[1].plot(rows[:,0],rows[:,1],label='Dephased pump');ax[1].plot(rows[:,0],rows[:,2],label='Gibbs');ax[1].axhline(0,color='black',lw=.6);ax[1].set(xlabel='Probe carrier energy (t_h)',ylabel='Second-order work coefficient');
    for x in ax:x.legend(fontsize=7);x.grid(alpha=.2)
    fig.tight_layout();fig.savefig(out/'figure14_thermal_probe.png',dpi=180);plt.close(fig);return a

def field(out):
    nodes=np.loadtxt(out/'r5_control_nodes.csv',delimiter=',',skiprows=1)[:,2];tau=.85;om=6.112484015;A=.42
    gaussian=A*A*np.sqrt(np.pi)/(4*tau)*(1+np.exp(-(om*tau)**2)+2*(om*tau)**2); shaped=6/5*np.sum(np.diff(nodes)**2)/.5; scale=.25/(.4e-9);time=hbar/(.25*e);Fscale=epsilon_0*c*scale**2*time
    return {'gaussian_field_L2':gaussian,'shaped_field_L2':float(shaped),'field_L2_ratio':float(shaped/gaussian),'shaped_peak_E_V_per_nm_example':float(max(abs(np.diff(nodes)))*3*scale/1e9),'local_plane_wave_fluence_gauss_mJ_cm2_example':float(gaussian*Fscale*.1),'local_plane_wave_fluence_shape_mJ_cm2_example':float(shaped*Fscale*.1),'example_t_h_eV':.25,'example_a_nm':.4}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=Path('results'));args=ap.parse_args();out=args.out;out.mkdir(exist_ok=True,parents=True)
    data={'units':'hbar=t_h=1','thermal':thermal(out),'field':field(out),'rings':[],'cube':[]};print('thermal and field',json.dumps({k:data[k] for k in ('thermal','field')}),flush=True);series=[]
    for L in (4,6,8):
        m=model((L,),L//2,L//2);r,g,p,tt,d=run(m);r['L']=L;r.update(charge_gap((L,),8,[0],r['initial_energy']));data['rings'].append(r);series.append((f'Ring L={L}',tt,d));print('ring',r,flush=True)
    shape=(2,2,2);twists=[np.pi/2]*3;m=model(shape,4,4,U=12,twists=twists);r,g,p,tt,d=run(m);r.update(charge_gap(shape,12,twists,r['initial_energy']));data['cube'].append(r);series.append(('3D cube, electronic',tt,d));print('cube',r,flush=True)
    pm=with_phonon(m,3);_,gp,_=ground(ham(pm,0));prev=None
    for M in (3,5,7):
        pm=with_phonon(m,M);p0=np.zeros((m['dim'],M),complex);p0[:,:3]=gp.reshape(m['dim'],3);r,g,p,tt,d=run(pm,initial=p0.ravel());r['initial_state']='embedded M=3 ground'
        if prev is not None:
            oldM,oldp=prev;old=np.zeros((m['dim'],M),complex);old[:,:oldM]=oldp.reshape(m['dim'],oldM);r['state_distance_to_previous_cutoff']=float(np.linalg.norm(p-old.ravel()))
        prev=(M,p);data['cube'].append(r);series.append((f'3D cube, mode M={M}',tt,d));print('cube phonon',r,flush=True)
        (out/'r6_verification.json').write_text(json.dumps(data,indent=2)+'\n')
    fig,ax=plt.subplots(1,2,figsize=(8.2,3.7));
    for i,(lab,t,d) in enumerate(series):ax[0 if i<3 else 1].plot(t,d,label=lab)
    for x in ax:x.set(xlabel='Time (hbar/t_h)',ylabel='Doublon/site');x.legend(fontsize=7);x.grid(alpha=.18)
    fig.tight_layout();fig.savefig(out/'figure13_half_filled_scaling.png',dpi=180);plt.close(fig)
    data['all_assertions_passed']=True;(out/'r6_verification.json').write_text(json.dumps(data,indent=2)+'\n');print('R6 PASS',flush=True)
if __name__=='__main__':main()
