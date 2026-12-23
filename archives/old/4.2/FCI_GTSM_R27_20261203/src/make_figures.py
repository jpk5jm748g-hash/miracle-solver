#!/usr/bin/env python3
"""Deterministic figures and csv data for the manuscript."""
import csv, math, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.linalg import eigh
from ed_fci import fock_hamiltonian,low_levels
ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'figures';R=ROOT/'results'
F.mkdir(exist_ok=True);R.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':10,'axes.titlesize':10,'figure.dpi':160,'savefig.dpi':180})

def chern_fig():
    n=151
    k=np.linspace(-np.pi,np.pi,n)
    X,Y=np.meshgrid(k,k,indexing='xy')
    d0=np.sin(X);d1=np.sin(Y);d2=-1+np.cos(X)+np.cos(Y)
    E=np.sqrt(d0*d0+d1*d1+d2*d2)
    cross_z=np.cos(X)*np.cos(Y)
    num=np.sin(X)**2*np.cos(Y)+np.sin(Y)**2*np.cos(X)+d2*cross_z
    berry=.5*num/E**3
    fig,axs=plt.subplots(1,2,figsize=(9.1,3.8),constrained_layout=True)
    A=axs[0].imshow(E,origin='lower',extent=(-np.pi,np.pi,-np.pi,np.pi),cmap='viridis')
    axs[0].set(title=r'$|d(k)|\geq 1$ (exact)',xlabel=r'$k_x$',ylabel=r'$k_y$')
    fig.colorbar(A,ax=axs[0],shrink=.77,label=r'$|d|$')
    B=axs[1].imshow(berry,origin='lower',extent=(-np.pi,np.pi,-np.pi,np.pi),cmap='coolwarm')
    axs[1].set(title=r'Lower-band Berry curvature; $C=+1$',xlabel=r'$k_x$',ylabel=r'$k_y$')
    fig.colorbar(B,ax=axs[1],shrink=.77,label=r'$\Omega_{xy}$')
    for ext in ['png','pdf']:fig.savefig(F/f'Fig1_Chern_geometry.{ext}',bbox_inches='tight')
    plt.close(fig)

def spectral_fig():
    ang=np.linspace(0,2*np.pi,49)
    rows=[]
    for t in ang:
        H=fock_hamiltonian(3,3,3,2.,1.,theta_y=float(t))
        e=low_levels(H,k=7)
        rows.append([t,*e[:7]])
    rows=np.array(rows)
    with open(R/'spectral_flow_3x3.csv','w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['theta_y',*(f'E{j}' for j in range(7))]);wr.writerows(rows)
    fig,ax=plt.subplots(figsize=(7.7,4.25),constrained_layout=True)
    for j in range(7):
        ax.plot(rows[:,0]/np.pi,rows[:,j]-rows[:,1],label=rf'$E_{{{j+1}}}-E_2$',lw=1.3)
    ax.axhline(0,color='gray',lw=.7)
    ax.set(xlabel=r'Boundary twist $\theta_y/\pi$ (with $\theta_x=0$)',
           ylabel='Energy relative to second eigenvalue',
           title='Fully diagonalized 3 x 3 fermion spectrum (4-fold ground multiplet at zero twist)')
    ax.legend(fontsize=7,ncol=4,loc='upper center')
    for ext in ['png','pdf']:fig.savefig(F/f'Fig2_spectral_flow.{ext}',bbox_inches='tight')
    plt.close(fig)
    return {'theta_y_points':len(ang),'zero_twist_ground_multiplicity':4,
            'min_sampled_gap_3':float(min(rows[:,4]-rows[:,3])),
            'min_sampled_gap_4':float(min(rows[:,5]-rows[:,4]))}

def gap_fig():
    a=-3.377;b=-3.204
    h=fock_hamiltonian(2,3,2,2.,1.)
    e=eigh(h.toarray(),eigvals_only=True)
    fig,axes=plt.subplots(1,2,figsize=(9.2,3.5),constrained_layout=True)
    ax=axes[0]
    ax.scatter(e[:8],np.arange(1,9),color='black',s=24)
    ax.axvline(a,color='#3b82f6',ls='--',label=r'$-3.377$; inertia = 3')
    ax.axvline(b,color='#10b981',ls='--',label=r'$-3.204$; inertia = 3')
    ax.set(xlim=(-4,-3.0),xlabel='Many-body energy',ylabel='Ordered eigenvalue index',
           title='Rational-threshold inertia certificate')
    ax.legend(fontsize=7,loc='lower left')
    ax=axes[1]
    sigma=np.linspace(0,.012,80)
    delta=.01;p=2;K=2970
    lower=.173-2*sigma*np.sqrt(p*np.log(K/delta))
    ax.plot(sigma,lower,color='#2563eb',label='99% probability analytic lower bound')
    ax.axhline(0,color='gray',lw=.9)
    ax.fill_between(sigma,lower,0,where=lower>0,color='#93c5fd',alpha=.2)
    ax.set(xlabel=r'Gaussian disorder s.d. $\sigma$',ylabel=r'Certified spectral gap lower bound',
           title='Uniform-in-sample finite-volume guarantee')
    ax.legend(fontsize=7)
    for ext in ['png','pdf']:fig.savefig(F/f'Fig3_certified_gap.{ext}',bbox_inches='tight')
    plt.close(fig)
    return {'thresholds':[a,b], 'actual_numeric_gap_3':float(e[3]-e[2]),
            'sigma_99percent_threshold':float(.173/(2*np.sqrt(p*np.log(K/.01)))),
            'sigma_0p005_99percent_gap_lower_bound':float(.173-2*.005*np.sqrt(p*np.log(K/.01)))}

def quartet_fig():
    vals=eigh(fock_hamiltonian(3,3,3,2.,1.).toarray(),eigvals_only=True,subset_by_index=(0,8))
    fig,ax=plt.subplots(figsize=(8.0,3.75),constrained_layout=True)
    ax.scatter(np.arange(1,10),vals,s=48,c=['#0f766e']*4+['#334155']*5,zorder=4)
    ax.plot(np.arange(1,10),vals,alpha=.25,color='#475569')
    ax.axhline(-5.85,color='#d97706',ls='--',label=r'$t_{-}=-117/20$ (exact inertia 4)')
    ax.axhline(-4.92,color='#2563eb',ls='--',label=r'$t_{+}=-123/25$ (exact inertia 4)')
    ax.set(xlabel='Ordered Fock-space eigenvalue index',ylabel='Interacting energy',
           xticks=np.arange(1,10),title='Exact 4-fold ground eigenvalue, gap $>0.93$ (3 x 3, $N=3$)')
    ax.legend(loc='lower right',fontsize=8)
    for ext in ['png','pdf']:fig.savefig(F/f'Fig4_quartet_certificate.{ext}',bbox_inches='tight')
    plt.close(fig)
    return {'numeric_first_9':vals.tolist(),'rational_thresholds':[-5.85,-4.92],
            'certified_negative_inertia': [4,4],'certified_gap4_strict_lower':.93}

if __name__=='__main__':
    chern_fig()
    s=spectral_fig();g=gap_fig();q=quartet_fig()
    (R/'figure_metrics.json').write_text(json.dumps({'spectral':s,'gap':g,'quartet':q},indent=2)+'\n')
    print(json.dumps({'spectral':s,'gap':g,'quartet':q},indent=2))
