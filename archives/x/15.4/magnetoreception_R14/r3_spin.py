"""R3: published molecular DFT tensors; exact static trace, no empirical fitting.
Source: Worster & Hore, Proposal to use superparamagnetic nanoparticles to test
 the role of cryptochrome in magnetoreception, SI Tables S1/S2 (Oxford ORA).
Units: mT input; angular frequencies rad/us; times us. All scans are model outputs.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import eigh
from scipy.constants import physical_constants, mu_0, hbar, k as kB
import csv, json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
muB=physical_constants['Bohr magneton'][0]
g=2.00231930436
G=g*muB/hbar*1e-9 # angular frequency per mT in rad/us
# (label, spin, xx, yy, zz, xy, xz, yz). Published entries, not native Robin CRY4.
A=[('N5',1,-.0925,-.0875,1.7569,.0029,0,0),('N10',1,-.0149,-.0237,.6046,-.0021,0,0),('H6',.5,-.2009,-.5271,-.4336,-.0328,0,0)]
B=[('N1',1,-.0336,.3303,.6680,.0924,-.1354,-.5318),('H1',.5,-.9920,-.2631,-.5398,-.2091,-.2003,.2803),('H4',.5,-.5596,-.4020,-.5021,-.1956,-.1657,.0762),('H7',.5,-.4355,-.2777,-.3770,-.1541,-.1239,.0864),('Hb1',.5,1.5808,1.5575,1.6752,-.0453,-.0506,.0988)]

def spin(s):
    m=np.arange(s,-s-1,-1); plus=np.diag(np.sqrt(s*(s+1)-m[1:]*(m[1:]+1)),1)
    return np.array([(plus+plus.T)/2,(plus-plus.T)/(2j),np.diag(m)],complex)
def embed(O,idx,dims):
    x=np.ones((1,1),complex)
    for j,d in enumerate(dims): x=np.kron(x,O if j==idx else np.eye(d))
    return x

def radical(rows):
    dims=[2]+[int(2*r[1]+1) for r in rows]; d=np.prod(dims)
    S=np.array([embed(a,0,dims) for a in spin(.5)])
    H=np.zeros((d,d),complex)
    for j,(_,s,xx,yy,zz,xy,xz,yz) in enumerate(rows):
        T=np.array([[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]])
        I=[embed(a,j+1,dims) for a in spin(s)]
        for u in range(3):
            for v in range(3):
                if T[u,v]: H+=G*T[u,v]*(S[u]@I[v])
    return H,S

def field(rad,b): return rad[0]+G*np.einsum('i,ijk->jk',b,rad[1])
def direction(th,ph=0):
    t,p=np.deg2rad([th,ph]);return np.array([np.sin(t)*np.cos(p),np.sin(t)*np.sin(p),np.cos(t)])

def spectrum(rad,b):
    E,U=eigh(field(rad,b)); d=len(E)
    O=np.array([U.conj().T@s@U for s in rad[1]])
    W=np.einsum('amn,bmn->mnab',O,O.conj()).reshape(d*d,9)/d
    return (E[:,None]-E[None,:]).ravel(),W

def factor(rad1,rad2,b,k=1,b2=None):
    # Exact factorized trace of P_S(t) P_S: integrate using real Lorentzian.
    w1,C1=spectrum(rad1,b); w2,C2=spectrum(rad2,b if b2 is None else b2)
    total=0j
    for j in range(0,len(w1),64):
        om=w1[j:j+64,None]+w2[None,:]
        total+=np.sum((C1[j:j+64]@C2.T)*(k*k/(k*k+om*om)))
    assert abs(total.imag)<1e-10
    return .25+4*total.real

def coupled(rad1,rad2,b,k=1,r_nm=None,axis=(0,0,1),J=0):
    H1,H2=field(rad1,b),field(rad2,b); d1,d2=len(H1),len(H2)
    H=np.kron(H1,np.eye(d2))+np.kron(np.eye(d1),H2)
    Sdot=sum(np.kron(rad1[1][i],rad2[1][i]) for i in range(3))
    P=np.eye(d1*d2)/4-Sdot
    if r_nm is not None:
        u=np.array(axis)/np.linalg.norm(axis)
        dd=mu_0/(4*np.pi)*(g*muB)**2/hbar/(r_nm*1e-9)**3*1e-6
        H+=dd*(Sdot-3*np.kron(np.einsum('i,ijk->jk',u,rad1[1]),np.einsum('i,ijk->jk',u,rad2[1])))
    H+=J*Sdot
    E,U=eigh(H); O=U.conj().T@P@U
    w=E[:,None]-E[None,:]
    y=(np.abs(O)**2*k*k/(k*k+w*w)).sum()/(d1*d2/4)
    # matrix of nuclear-space effect, exact for the same static equal-rate model
    return float(y),float(np.linalg.norm(H-H.conj().T)),float(np.linalg.norm(U.conj().T@U-np.eye(len(E))))

def main():
    r2=(radical(A[:2]),radical(B[:1])); r4=(radical(A[:2]),radical(B[:2])); r8=(radical(A),radical(B))
    # all 8 nuclei with no exchange/dipolar coupling, 3456 spin dimension.
    # full matrices for smaller coupled controls (108 and 216 dimensions).
    rows=[]; maxdiff=0.;maxrev=0.;maxherm=0.;maxorth=0.
    for sp in (.5,1.):
        S=spin(sp);assert np.max(np.abs(S[0]@S[1]-S[1]@S[0]-1j*S[2]))<1e-14
    assert abs(factor(radical([]),radical([]),np.array([0.,0.,0.]))-1)<1e-14
    for th in range(0,181,10):
        b=.05*direction(th)
        y3=factor(*r2,b); y4=factor(*r4,b); y8=factor(*r8,b)
        yc,h,o=coupled(*r4,b,r_nm=1.8,axis=(0,0,1))
        chk,h0,o0=coupled(*r4,b)
        maxdiff=max(maxdiff,abs(chk-y4));maxherm=max(maxherm,h,h0);maxorth=max(maxorth,o,o0)
        maxrev=max(maxrev,abs(y8-factor(*r8,-b)))
        rows.append([th,y3,y4,y8,yc])
    np.savetxt(ROOT/'r3_angles.csv',rows,delimiter=',',header='theta_deg,three_nuclei,four_nuclei,eight_nuclei,four_nuclei_dipole_z_1p8nm',comments='')
    # sensitivity to source N5 matrix discrepancy: alternate published xx -0.0995
    alt=[tuple([A[0][0],A[0][1],-.0995,*A[0][3:]])]+A[1:]
    ralt=(radical(alt),r8[1])
    altrows=[]
    for th in range(0,181,30):
        b=.05*direction(th); a=factor(*r8,b);z=factor(*ralt,b)
        altrows.append([th,a,z,z-a])
    np.savetxt(ROOT/'r3_source_variation.csv',altrows,delimiter=',',header='theta_deg,printed_xx,alternate_xx,difference',comments='')
    # 8-spin direction/intensity grid: fixed xz great circle, no global max claim
    grid=[]
    for field_mT in (.025,.065):
        for th in range(0,181,30): grid.append([field_mT,th,factor(*r8,field_mT*direction(th))])
    np.savetxt(ROOT/'r3_field_grid.csv',grid,delimiter=',',header='B_mT,theta_deg,yield',comments='')
    # Hybrid illustrative configuration: fixed dipole-axis local field +/- 5mT,
    # both radicals see the same field; thermal two-state occupation or fixed +.
    R=25e-9; M=480e3; T=310.;moment=M*4*np.pi*R**3/3
    r=(mu_0/(4*np.pi)*2*moment/.005)**(1/3)
    hrows=[];hybrid_rev=0.
    for th in range(0,181,15):
        b=.05*direction(th); z=np.array([0.,0.,5.]);w=1/(1+np.exp(-2*moment*b[2]*1e-3/(kB*T)))
        yplus=factor(*r8,b+z); yminus=factor(*r8,b-z)
        yrev=(1-w)*factor(*r8,-b+z)+w*factor(*r8,-b-z)
        ytherm=w*yplus+(1-w)*yminus
        hybrid_rev=max(hybrid_rev,abs(ytherm-yrev))
        hrows.append([th,w,yplus,yminus,ytherm,yrev])
    np.savetxt(ROOT/'r3_hybrid.csv',hrows,delimiter=',',header='theta_deg,p_plus,y_fixed_plus,y_fixed_minus,y_thermal,y_thermal_reversed',comments='')
    # data provenance and validation
    with open(ROOT/'r3_tensors.csv','w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['radical','nucleus','I','Axx_mT','Ayy_mT','Azz_mT','Axy_mT','Axz_mT','Ayz_mT']);wr.writerows([['FAD',*r] for r in A]+[['Trp',*r] for r in B])
    a=np.array(rows); hh=np.array(hrows); ranges=np.ptp(a[:,1:],axis=0)
    info={'gamma_rad_us_mT':G,'dimension_8':int(len(r8[0][0])*len(r8[1][0])),'dimension_4':int(len(r4[0][0])*len(r4[1][0])),'great_circle_sampled_contrasts':ranges.tolist(),'crosscheck_factor_vs_full':maxdiff,'field_reversal_error':maxrev,'hermiticity_error_F':maxherm,'eigenvector_orthogonality_F':maxorth,'source_variant_max_change':float(np.max(np.abs(np.array(altrows)[:,-1]))),'hybrid_fixed_contrast':float(np.ptp(hh[:,2])),'hybrid_thermal_contrast':float(np.ptp(hh[:,4])),'hybrid_thermal_reversal_error':hybrid_rev,'hybrid_moment_Am2':moment,'hybrid_axial_distance_nm':r*1e9,'hybrid_beta_mB':moment*50e-6/(kB*T)}
    assert maxdiff<1e-10 and maxrev<1e-10 and maxherm<1e-9 and np.all((a[:,1:]>=0)&(a[:,1:]<=1))
    assert info['hybrid_thermal_reversal_error']<1e-10
    (ROOT/'r3_results.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps(info,indent=2))
    fig,ax=plt.subplots(figsize=(6.8,3.7))
    for j,l in enumerate(['3 nuclei','4 nuclei','8 nuclei','4 nuclei + dipolar'],1):ax.plot(a[:,0],a[:,j],marker='.',label=l)
    ax.set(xlabel='Field angle in xz plane (deg)',ylabel='Singlet yield',title='Published DFT tensors; 50 microtesla, 1 microsecond');ax.legend(fontsize=8);ax.grid(alpha=.25);fig.tight_layout();fig.savefig(ROOT/'r3_angles.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.8,3.6));ax.plot(hh[:,0],hh[:,2],'.-',label='Fixed + moment');ax.plot(hh[:,0],hh[:,4],'.-',label='Thermal two-state');ax.set(xlabel='Field angle in xz plane (deg)',ylabel='Singlet yield',title='Illustrative hybrid: local field 5 mT');ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(ROOT/'r3_hybrid.pdf');plt.close(fig)
if __name__=='__main__':main()
