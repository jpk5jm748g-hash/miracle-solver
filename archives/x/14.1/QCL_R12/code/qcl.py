"""R1: finite-volume reference stack, Fröhlich emission, resonant GKSL cycle.
Run from any directory: python code/qcl.py. SI unless suffix or rates in ps^-1.
This is a reduced benchmark, not a predictive full-device NEGF implementation.
"""
from pathlib import Path
import csv, json, itertools
import numpy as np
from scipy.constants import hbar, h, c, e, m_e, epsilon_0, k as kB
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.integrate import trapezoid
from scipy.special import erfcx
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; F=ROOT/'figures'
D.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
# Materials 2019, 12, 1621, Sec 3.5: nominal alternating layer thicknesses.
TH=np.array([4,1.9,.7,5.8,.9,5.7,.9,5,2.2,3.4,1.4,3.3,1.3,3.2,1.5,3.1,1.9,3,2.3,2.9,2.5,2.9]); L=TH.sum(); FIELD=.005 # eV/nm = 50 kV/cm
# illustrative material inputs, not extracted from the growth sample
MW=.043; MB=.075; OFFSET=.52; ELO=.034; ES=13.9; EI=11.6; NR=3.2; NG=3.4; HWHM=.012 # eV
K0=4.; PHI=1.; ASP=1e-4 # ps^-1
AI=4. # cm^-1
AREA=12e-6*3e-3; VC=.5; RS=.15; RTH=3.; TS=300.; AUX=0. # chip benchmark, no auxiliary

def bands(dx=.05,periods=3):
    n=round(periods*L/dx); dx=periods*L/n
    z=(np.arange(n)+.5)*dx-periods*L/2
    b=np.searchsorted(np.cumsum(TH),(z+L/2)%L)%2==0
    m=np.where(b,MB,MW); V=OFFSET*b-FIELD*z
    coef=hbar**2/(2*m_e*e*1e-18); a=2/(m[:-1]+m[1:]); off=-coef*a/dx**2
    diag=V+np.r_[2*coef/m[0]/dx**2,-off]+np.r_[-off,2*coef/m[-1]/dx**2]
    E,v=eigh_tridiagonal(diag,off,select='v',select_range=(-.4,.65))
    loc=np.sum(v[abs(z)<L/2]**2,axis=0)
    choices=[]
    for u in range(len(E)):
        for l in range(u):
            gap=E[u]-E[l]
            if loc[u]>.65 and loc[l]>.65 and .24<gap<.29:
                dip=abs(np.dot(v[:,u]*z,v[:,l])); choices.append((dip,u,l))
    dip,u,l=max(choices)
    res=max(np.linalg.norm(diag*v[:,j]+np.r_[off*v[1:,j],0]+np.r_[0,off*v[:-1,j]]-E[j]*v[:,j]) for j in [u,l])
    return dict(z=z,V=V,E=E,v=v,loc=loc,u=u,l=l,dip=dip,gap=E[u]-E[l],dx=dx,res=res)

def lo_rate(B):
    # k_parallel=0, spontaneous bulk LO emission; parabolic final in-plane mass MW.
    # Fourier integral evaluated by zero-padded FFT; compare different padding.
    gap=B['gap']; qpar=np.sqrt(2*MW*m_e*(gap-ELO)*e)/hbar
    f=B['v'][:,B['u']]*B['v'][:,B['l']]; dz=B['dx']*1e-9
    def integral(mult):
        n=2**int(np.ceil(np.log2(len(f)*mult)))
        q=2*np.pi*np.fft.fftshift(np.fft.fftfreq(n,dz)); form=np.fft.fftshift(np.fft.fft(f,n))
        return trapezoid(abs(form)**2/(qpar*qpar+q*q),q)
    C=e*e*ELO*e/(2*epsilon_0)*(1/EI-1/ES)
    pref=MW*m_e*C/(2*np.pi*hbar**3)*1e-12
    return pref*integral(8),pref*integral(16)

def params(B):
    gap=B['gap']; dip=B['dip']*1e-9
    sigma=(gap*e/hbar)*(e*dip)**2/(NR*epsilon_0*c*(HWHM*e))
    # sigma [m^2]; optical homogeneous HWHM held fixed by reduced optical closure
    a,_=lo_rate(B); return gap,FIELD*L-gap,sigma,a

def rates(T,gap,Q,a):
    b=a*np.exp(-gap*e/(kB*T)); r=K0*np.exp(-Q*e/(kB*T)); return a+ASP,b,K0,r

def pop(s,Om,T,gap,Q,a):
    A,b,k,r=rates(T,gap,Q,a); gam=PHI+(r+A+s)/2; W=2*Om*Om/gam
    U=A+s; B=b+s
    w=np.array([W*k+U*k+B*W,W*B+r*B+W*k,r*U+W*U+r*W]); p=w/w.sum()
    j=k*p[2]-r*p[0]; return p,j,W,gam

def dm(s,Om,T,gap,Q,a):
    A,b,k,r=rates(T,gap,Q,a); H=np.zeros((3,3),complex); H[0,1]=H[1,0]=Om
    jumps=[]
    for i,j,x in [(2,1,A+s),(1,2,b+s),(0,2,k),(2,0,r)]:
        M=np.zeros((3,3),complex); M[i,j]=np.sqrt(x); jumps.append(M)
    # projector pure dephasing at each of i,u: sum gives gamma_phi for i-u coherence
    for j in (0,1):
        M=np.zeros((3,3),complex); M[j,j]=np.sqrt(PHI); jumps.append(M)
    def rhs(x):
        y=-1j*(H@x-x@H)
        for M in jumps:
            MM=M.conj().T@M; y+=M@x@M.conj().T-.5*(MM@x+x@MM)
        return y
    mat=np.column_stack([rhs(np.eye(9,dtype=complex)[:,j].reshape(3,3)).ravel() for j in range(9)])
    mat[0,:]=np.eye(3).ravel(); target=np.zeros(9,complex); target[0]=1
    rho=np.linalg.solve(mat,target).reshape(3,3)
    return rho,np.max(abs(rhs(rho)))

def op(T,N,am,ns,Om,pp):
    gap,Q,sigma,a=pp; G=.75*(1-np.exp(-N/18)); ns=ns*1e15 # 10^11 cm^-2
    loss=(AI+am)*100; dt=loss*L*1e-9/(G*sigma*ns)
    p0,j0,_,_=pop(0,Om,T,gap,Q,a); d0=p0[1]-p0[2]
    if d0>dt:
        # unique branch (strict monotonicity in positive-inversion region)
        upper=1.
        while pop(upper,Om,T,gap,Q,a)[0]@np.array([0,1,-1])>dt: upper*=2
        s=brentq(lambda x:pop(x,Om,T,gap,Q,a)[0]@np.array([0,1,-1])-dt,0,upper,xtol=1e-13)
    else: s=0.
    p,j,W,gam=pop(s,Om,T,gap,Q,a); i=e*ns*j*1e12*AREA; V=N*FIELD*L+VC+RS*i
    pg=s*(p[1]-p[2]); net=pg+ASP*p[1]
    P=N*i*gap*pg/j*am/(AI+am) if j>0 else 0.
    Pelec=i*V; eta=P/(Pelec+AUX) if Pelec>0 else 0.
    S=s*1e12/(G*sigma*c/NG)
    ledger=(N*i*Q+N*i*gap*(1-pg/j)+N*i*gap*pg/j*AI/(AI+am)+i*(VC+RS*i)) if j>0 else 0.
    return dict(T=T,N=N,am=am,ns=ns/1e15,Om=Om,conf=G,d0=d0,dth=dt,s=s,pi=p[0],pu=p[1],pl=p[2],j=j,J_kAcm2=i/AREA/1e7,I=i,V=V,P=P,Pin=Pelec,eta=eta,net_lasing=pg/j if j>0 else 0.,net_all_photons=net/j if j>0 else 0.,gross_photons=(s+ASP)*p[1]/j if j>0 else 0.,S=S,W=W,gamma_iu=gam,heat=Pelec-P,ledger_res=Pelec-P-ledger,margin=G*sigma*ns*d0/(L*1e-9)/100-(AI+am))

def table(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def main():
    B=bands(.025,3); pp=params(B); gap,Q,sigma,a=pp; print('pair',gap,B['dip'],Q,sigma,a)
    conv=[]
    for dx,npd in itertools.product([.1,.05,.025,.0125],[3,5]):
        C=bands(dx,npd); rr,rr2=lo_rate(C)
        conv.append(dict(dx_nm=C['dx'],periods=npd,Eu_eV=C['E'][C['u']],El_eV=C['E'][C['l']],gap_eV=C['gap'],dip_nm=C['dip'],loc_u=C['loc'][C['u']],loc_l=C['loc'][C['l']],res_eV=C['res'],LO_ps=rr,LO_fft16_ps=rr2))
    table(D/'convergence.csv',conv)
    np.savez_compressed(D/'states.npz',z_nm=B['z'],potential_eV=B['V'],E_eV=B['E'],psi_cell=B['v'],u=B['u'],l=B['l'])
    table(D/'layers.csv',[dict(index=i+1,material='InAlAs' if i%2==0 else 'InGaAs',thickness_nm=x,start_nm=sum(TH[:i]),end_nm=sum(TH[:i+1])) for i,x in enumerate(TH)])
    grid=[op(300,N,am,ns,Om,pp) for N,am,ns,Om in itertools.product([20,30,40,50,60],[1,2,4,6,8,10,15,20],[1,2,3,4,5],[.3,.6,1.,1.5,2.])]
    table(D/'grid_300K.csv',grid); unrestricted=max(grid,key=lambda z:z['eta']); feasible=sorted([z for z in grid if z['J_kAcm2']<=5.],key=lambda z:z['eta'],reverse=True); best=feasible[0]; print('best constrained',best)
    # Scan thermal roots for selected grid winner, not global thermal optimization.
    kw=[best[k] for k in ['N','am','ns','Om']]
    def therm(T): return T-TS-RTH*op(T,*kw,pp)['heat']
    Ts=np.linspace(TS,650,701); roots=[]
    for l,u in zip(Ts[:-1],Ts[1:]):
        if therm(l)*therm(u)<0 or therm(l)==0:
            rt=brentq(therm,l,u); z=op(rt,*kw,pp); z['thermal_res_K']=therm(rt); z['thermal_slope']=(therm(rt+.01)-therm(rt-.01))/.02; roots.append(z)
    if not roots: raise RuntimeError('no thermal root in scan')
    hot=roots[0]; table(D/'thermal_roots.csv',roots)
    # Full 3x3 stationary GKSL cross-check across diverse grid points.
    tests=[]
    for row in grid+[hot]:
        rho,res=dm(row['s'],row['Om'],row['T'],gap,Q,a)
        err=max(abs(np.diag(rho).real-np.array([row['pi'],row['pu'],row['pl']])))
        tests.append((err,res,np.linalg.eigvalsh(rho).min()))
    tests=np.array(tests); assert tests[:,0].max()<1e-10 and tests[:,1].max()<1e-10 and tests[:,2].min()>-1e-10
    assert max(abs(z['ledger_res']) for z in grid+[hot])<1e-10
    assert all(abs(z['pu']-z['pl']-z['dth'])<1e-10 for z in grid+[hot] if z['s']>0)
    assert all(abs(z['pi']+z['pu']+z['pl']-1)<1e-12 and z['j']>=0 for z in grid+[hot])
    assert all(0<=z['eta']<=1 and z['net_all_photons']<=1+1e-10 for z in grid if z['s']>0)
    # plot states and design; density normalized in nm^-1, arbitrary visual amplitude
    plt.rcParams.update({'font.size':10,'figure.dpi':160,'axes.spines.top':False,'axes.spines.right':False})
    z=B['z']; mask=abs(z)<L/2; fig,ax=plt.subplots(figsize=(7,3.5)); ax.plot(z[mask],B['V'][mask],color='#374151',lw=1,label='Conduction band')
    for j,col,name in [(B['u'],'#b45309','Upper candidate'),(B['l'],'#126782','Lower candidate')]:
        ax.axhline(B['E'][j],color=col,lw=.6,ls=':'); ax.plot(z[mask],B['E'][j]+.7*B['v'][mask,j]**2/B['dx'],color=col,label=name)
    ax.set(xlabel='Growth coordinate (nm)',ylabel='Energy (eV)',title='Nominal biased active period: envelope states'); ax.legend(loc='upper right',fontsize=8); fig.tight_layout(); fig.savefig(F/'active_layer.pdf'); fig.savefig(F/'active_layer.png'); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,3.4));
    for N in [20,30,40,50,60]:
        ax.plot([1,2,4,6,8,10,15,20],[100*max((z['eta'] for z in feasible if z['N']==N and z['am']==am),default=0.) for am in [1,2,4,6,8,10,15,20]],marker='o',ms=3,label=f'{N} periods')
    ax.set(xlabel='Output coupling loss (cm$^{-1}$)',ylabel='Best chip WPE on grid (%)',title='Isothermal grid, 300 K; J <= 5 kA/cm²'); ax.legend(ncol=2,fontsize=8); fig.tight_layout(); fig.savefig(F/'optimization.pdf'); plt.close(fig)
    curve=[op(T,*kw,pp) for T in np.linspace(100,650,111)]; table(D/'temperature.csv',curve)
    fig,ax=plt.subplots(figsize=(7,3.3)); ax.plot([x['T'] for x in curve],[x['margin'] for x in curve],label='Small-signal gain margin'); ax.axhline(0,color='gray',ls='--'); ax.axvline(hot['T'],color='#b45309',ls=':',label='Thermal root'); ax.set(xlabel='Prescribed lattice temperature (K)',ylabel='Gain margin (cm$^{-1}$)',title='Temperature sensitivity of selected model'); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(F/'thermal.pdf'); plt.close(fig)
    p0,j0,_,_=pop(0,best['Om'],300,gap,Q,a); nth=(AI+best['am'])*100*L*1e-9/(best['conf']*sigma*(p0[1]-p0[2])); jth=e*nth*j0*1e12/1e7
    broad=HWHM/(.003)*np.sqrt(np.pi/2)*erfcx(HWHM/(np.sqrt(2)*.003))
    result=dict(power_max_constrained=max(feasible,key=lambda z:z['P']),feasible_count=len(feasible),runner_up_eta=feasible[1]['eta'],unrestricted=unrestricted,density_threshold_cm2=nth/1e4,density_path_Jth_kAcm2=jth,gaussian_3meV_peak_factor=broad,period_nm=L,field_kVcm=FIELD*1e4,gap_eV=gap,wavelength_um=h*c/(gap*e)*1e6,dip_nm=B['dip'],Q_eV=Q,lo_ps=a,sigma_m2=sigma,upper_eV=B['E'][B['u']],lower_eV=B['E'][B['l']],grid_size=len(grid),lasing_count=sum(z['s']>0 for z in grid),best=best,hot=hot,thermal_root_count=len(roots),dm_cases=len(tests),dm_error=tests[:,0].max(),dm_residual=tests[:,1].max(),dm_min_eigenvalue=tests[:,2].min(),max_energy_res=max(abs(z['ledger_res']) for z in grid+[hot]))
    (D/'results.json').write_text(json.dumps(result,indent=2)); print(json.dumps(result,indent=2))
if __name__=='__main__': main()
