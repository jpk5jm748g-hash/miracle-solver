#!/usr/bin/env python3
"""R5 smooth phase control: 40 cubic-C1 link-phase segments + independent ODE.
The numerical optimizer supplies an explicit finite-dimensional control witness;
only the algebraic Lie-rank proof (verify_r5.py) gives dense controllability.
Set --optimize to regenerate amplitudes; default checks saved nodes and work.
"""
import argparse,csv,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.linalg import eigh
from scipy.optimize import minimize
from scipy.integrate import solve_ivp
import verify_r5 as R5
import verify_r2 as R2

N=40;DURATION=.5;TARGET=.2449288201493057;PENALTY=250.
C1=.5-np.sqrt(3)/6; C2=.5+np.sqrt(3)/6
A1=(3-2*np.sqrt(3))/12; A2=(3+2*np.sqrt(3))/12

def matrices():
    q=R5.build_integer_data();m=R2.ring_mats()
    b=np.asarray(q['B'],dtype=float);Q,_=np.linalg.qr(b)
    ground=eigh(m['H0'])[1][:,0];state=Q.conj().T@ground
    mats={name:Q.conj().T@m[key]@Q for name,key in [('Hu','Hu'),('Hc','hc'),('Hs','hs'),('D','D'),('S','S')]}
    mats['ground']=state
    assert abs(np.linalg.norm(state)-1)<1e-12
    assert np.linalg.norm(Q@state-ground)<1e-11
    return mats

def fstate(x,mats,sub=12,gradient=True):
    nodes=np.r_[0.,x,0.]; h=DURATION/sub
    HU,HC,HS,D=mats['Hu'],mats['Hc'],mats['Hs'],mats['D'];T=HC
    states=[mats['ground']]; Us=[]; d0=[]; d1=[]; ids=[]
    for j in range(N):
        for k in range(sub):
            z1=(k+C1)/sub;z2=(k+C2)/sub
            s1=3*z1*z1-2*z1**3;s2=3*z2*z2-2*z2**3
            v1=nodes[j]*(1-s1)+nodes[j+1]*s1
            v2=nodes[j]*(1-s2)+nodes[j+1]*s2
            H1=HU+np.cos(v1)*HC+np.sin(v1)*HS
            H2=HU+np.cos(v2)*HC+np.sin(v2)*HS
            H1d=-np.sin(v1)*HC+np.cos(v1)*HS
            H2d=-np.sin(v2)*HC+np.cos(v2)*HS
            for a,b in ((A2,A1),(A1,A2)):
                M=a*H1+b*H2
                e,V=eigh(M);phase=np.exp(-1j*h*e)
                U=(V*phase[None,:])@V.conj().T
                if gradient:
                    kernel=(-1j*h)*np.exp(-.5j*h*(e[:,None]+e[None,:]))*np.sinc((e[:,None]-e[None,:])*h/(2*np.pi))
                    md0=a*(1-s1)*H1d+b*(1-s2)*H2d
                    md1=a*s1*H1d+b*s2*H2d
                    du0=V@(kernel*(V.conj().T@md0@V))@V.conj().T
                    du1=V@(kernel*(V.conj().T@md1@V))@V.conj().T
                    d0.append(du0);d1.append(du1)
                states.append(U@states[-1]);Us.append(U);ids.append(j)
    psi=states[-1];nowD=float(np.vdot(psi,D@psi).real)
    Ekin=float(np.vdot(psi,T@psi).real)
    residual=nowD-TARGET
    cost=(Ekin+4)+PENALTY*residual**2
    if not gradient:return {'cost':cost,'kinetic_excess':Ekin+4,'D_final':nowD,'D_residual':residual,'norm':np.linalg.norm(psi)}
    adj=T@psi+2*PENALTY*residual*(D@psi)
    grad=np.zeros(N-1)
    for i in range(len(Us)-1,-1,-1):
        j=ids[i]
        if j>0:grad[j-1]+=2*np.vdot(adj,d0[i]@states[i]).real
        if j<N-1:grad[j]+=2*np.vdot(adj,d1[i]@states[i]).real
        adj=Us[i].conj().T@adj
    return cost,grad

def waveform(t,nodes):
    dt=DURATION
    if t<=0:return 0.,0.
    if t>=N*dt:return 0.,0.
    j=min(N-1,int(t/dt));z=(t-j*dt)/dt
    s=z*z*(3-2*z); sp=6*z*(1-z)/dt
    return nodes[j]*(1-s)+nodes[j+1]*s,(nodes[j+1]-nodes[j])*sp

def continuous_ode(x,mats,rtol=4e-12,atol=5e-13):
    nodes=np.r_[0.,x,0.];HU,HC,HS=mats['Hu'],mats['Hc'],mats['Hs']
    H0=HU+HC;D=mats['D'];S=mats['S'];psi0=mats['ground']
    W0=0j;y=np.r_[psi0,[W0]]
    grid=[];max_relative_norm=0.;nfev=0
    def expect(p,M):return float(np.vdot(p,M@p).real)
    for j in range(N):
        ta=j*DURATION;tb=(j+1)*DURATION
        def rhs(t,y):
            aa,da=waveform(t,nodes);h=HU+HC*np.cos(aa)+HS*np.sin(aa)
            dh=-HC*np.sin(aa)+HS*np.cos(aa)
            return np.r_[-1j*(h@y[:-1]),complex(expect(y[:-1],dh)*da)]
        sol=solve_ivp(rhs,(ta,tb),y,method='DOP853',rtol=rtol,atol=atol,
                      t_eval=np.linspace(ta,tb,17),max_step=DURATION/12)
        if not sol.success:raise RuntimeError(sol.message)
        nfev+=sol.nfev
        for ti,yi in zip(sol.t[:-1],sol.y.T[:-1]):
            aa,da=waveform(float(ti),nodes);p=yi[:-1]
            ein=expect(p,HU+HC*np.cos(aa)+HS*np.sin(aa))
            grid.append([float(ti),aa,-da,expect(p,D),expect(p,S),ein,float(yi[-1].real),expect(p,HC),expect(p,-HC*np.sin(aa)+HS*np.cos(aa))])
        y=sol.y[:,-1]
        max_relative_norm=max(max_relative_norm,max(abs(np.sum(abs(sol.y[:-1,:])**2,axis=0)-1)))
    t=N*DURATION;aa,da=waveform(t,nodes);pf=y[:-1]
    Hfi=expect(pf,H0);E0=expect(psi0,H0)
    info={'pulse_segments':N,'total_duration':N*DURATION,'control_nodes_count':N+1,
          'max_abs_vector_potential':float(max(abs(nodes))),
          'max_abs_electric_field':float(max(1.5*abs(nodes[j+1]-nodes[j])/DURATION for j in range(N))),
          'D_initial':expect(psi0,D),'D_target':TARGET,'D_final':expect(pf,D),
          'D_target_mismatch':expect(pf,D)-TARGET,'S_initial':expect(psi0,S),
          'S_final':expect(pf,S),'kinetic_final':expect(pf,HC),'kinetic_excess':expect(pf,HC)+4,
          'ground_energy':E0,'final_energy':Hfi,'work_integrated':float(y[-1].real),
          'work_from_energies':Hfi-E0,'work_ledger_residual':float(y[-1].real)-(Hfi-E0),
          'fundamental_exact_energy_cost_at_observed_D':-4+32*expect(pf,D)-E0,
          'fundamental_exact_energy_cost_at_target_D':-4+32*TARGET-E0,
          'fraction_fundamental_cost':(-4+32*expect(pf,D)-E0)/(Hfi-E0),
          'max_norm_residual':float(max_relative_norm),'ode_nfev':nfev}
    grid.append([t,aa,-da,info['D_final'],info['S_final'],info['final_energy'],info['work_integrated'],info['kinetic_final'],expect(pf,-HC*np.sin(aa)+HS*np.cos(aa))])
    return info,grid

def generate_optimized(mats,sub=12,seeds=2):
    best=float('inf');xbest=None;logs=[]
    rng=np.random.default_rng(20261124)
    for seed in range(seeds):
        x0=rng.uniform(-np.pi,np.pi,N-1) if seed==0 else rng.normal(0,1.5,N-1)
        res=minimize(lambda x:fstate(x,mats,sub=sub,gradient=True),x0,jac=True,method='L-BFGS-B',
                     bounds=[(-np.pi,np.pi)]*(N-1),options={'maxiter':500,'ftol':1e-13,'gtol':1e-9})
        logs.append({'trial':seed,'cost':float(res.fun),'nit':int(res.nit),'success':bool(res.success),'message':str(res.message)})
        if res.fun<best:best=float(res.fun);xbest=res.x
    return xbest,logs

def plot(out,rec,info,nodes):
    a=np.asarray(rec);fig,ax=plt.subplots(3,1,figsize=(9,7.5),sharex=True)
    ax[0].plot(a[:,0],a[:,1],label='A(t)',color='#164d75')
    ax[0].plot(a[:,0],a[:,2],label='E(t) = -dA/dt',color='#d07f3c',alpha=.9)
    ax[0].set_ylabel('Peierls field (dimensionless)');ax[0].legend(fontsize=8)
    ax[1].plot(a[:,0],a[:,3],label='Doublon/site',color='#ab3030')
    ax[1].axhline(TARGET,ls='--',color='black',lw=1,label='Target')
    ax[1].plot(a[:,0],a[:,4],label='Staggered spin correlator',color='#289564')
    ax[1].set_ylabel('Finite-ring observable');ax[1].legend(fontsize=8)
    ax[2].plot(a[:,0],a[:,5]-info['ground_energy'],label='Internal energy change',color='#164d75')
    ax[2].plot(a[:,0],a[:,6],ls='--',label='Integrated electromagnetic work',color='#cc5b43')
    ax[2].set(xlabel='Time (hbar/t_h)',ylabel='Energy (t_h)');ax[2].legend(fontsize=8)
    for aa in ax:aa.grid(alpha=.16)
    fig.suptitle('Continuous C1 Peierls-phase protocol, unitary dynamics and energy ledger',fontsize=11)
    fig.tight_layout();fig.savefig(out/'figure12_smooth_control_work.png',dpi=180);plt.close(fig)


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=Path('results'))
    p.add_argument('--optimize',action='store_true',help='regenerate deterministic C1 nodes by CF4 adjoint gradient')
    p.add_argument('--sub',type=int,default=48,help='CF4 substeps per 0.5-time segment (default 48)')
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    mats=matrices()
    filename=args.out/'r5_control_nodes.csv'
    if args.optimize or not filename.exists():
        nodes,optim=generate_optimized(mats,sub=12,seeds=2)
        refine=minimize(lambda a:fstate(a,mats,sub=args.sub,gradient=True),nodes,
                        jac=True,method='L-BFGS-B',bounds=[(-np.pi,np.pi)]*(N-1),
                        options={'maxiter':130,'ftol':1e-13,'gtol':1e-10})
        nodes=refine.x
        optim.append({'stage':'CF4 high-order refinement','substeps':args.sub,
                      'cost':float(refine.fun),'nit':int(refine.nit),
                      'success':bool(refine.success),'message':str(refine.message)})
        with filename.open('w',newline='') as f:
            wr=csv.writer(f);wr.writerow(['node','time','peierls_phase'])
            for j,value in enumerate(np.r_[0.,nodes,0.]):wr.writerow([j,j*DURATION,format(value,'.17g')])
        (args.out/'r5_control_optimizer_log.json').write_text(json.dumps(optim,indent=2))
    with filename.open() as f:
        nodes=np.array([float(r['peierls_phase']) for r in csv.DictReader(f)])
    assert len(nodes)==N+1 and nodes[0]==0 and nodes[-1]==0
    x=nodes[1:-1]
    cf4=fstate(x,mats,sub=args.sub,gradient=False)
    info,record=continuous_ode(x,mats)
    with (args.out/'r5_control_dynamics.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['t','A','electric_field','D','S_pi','energy','work','kinetic_energy','partial_A_energy']);wr.writerows(record)
    info['CF4_optimizer_reconstruction']=cf4
    (args.out/'r5_control_verification.json').write_text(json.dumps(info,indent=2))
    plot(args.out,record,info,nodes)
    print(json.dumps(info,indent=2))
    assert info['kinetic_excess']<4e-4, 'continuous protocol must be near exact frontier'
    assert abs(info['D_target_mismatch'])<1e-3
    assert abs(info['work_ledger_residual'])<1e-7
    assert info['max_norm_residual']<1e-8
    assert info['fraction_fundamental_cost']>.999
    print('R5 CONTINUOUS CONTROL: PASS')
if __name__=='__main__':main()
