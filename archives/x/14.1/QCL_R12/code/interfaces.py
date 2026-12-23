"""Illustrative microscopic matrix elements and integrated reduced model.
Material, linewidth, occupations, reset and packaging inputs are assumed, not fit to device measurements.
"""
import json,itertools
import numpy as np
from scipy.constants import hbar,h,c,e,m_e,epsilon_0,k as kB
from scipy.integrate import trapezoid
from scipy.optimize import brentq
from scipy.signal import fftconvolve
import qcl as r
from r2 import lo_thermal,slab,spectrum,pairs

def matrix_elements():
    d=np.load(r.D/'r2_hartree.npz');z=d['z_nm'];dz=z[1]-z[0];p=d['states'];g=d['E_eV'][0]-d['E_eV'][1];m=r.MW*m_e;q=np.sqrt(2*m*g*e)/hbar;qs=m*e**2/(2*np.pi*epsilon_0*r.ES*hbar**2)
    f=p[:,0]*p[:,1];lags=np.arange(-len(f)+1,len(f))*dz*1e-9;kernel=np.exp(-q*abs(lags));form=float(np.dot(f,fftconvolve(f,kernel,mode='same')));V=e**2/(2*epsilon_0*r.ES*(q+qs))*form;partner=5e14;ee=m*partner*V**2/(2*hbar**3)*1e-12
    # delta Ec displacement, independent Gaussian interfaces (mass-step contribution neglected)
    boundaries=np.concatenate([np.cumsum(r.TH)[:-1]-r.L/2,[-r.L/2]]);delta=.15e-9;Lc=8e-9
    inter=np.interp(boundaries,z,f)/(dz*1e-9);Sv=np.pi*delta**2*Lc**2*np.exp(-(q*Lc)**2/4);ir=m/hbar**3*(r.OFFSET*e)**2*np.sum(inter**2)*Sv*1e-12
    # sheet impurity at center of one period; simplified screened Coulomb, uncorrelated impurities
    Fi=float(np.dot(f,np.exp(-q*abs(z)*1e-9)));Vi=e**2/(2*epsilon_0*r.ES*(q+qs))*Fi;imp=m*1e15*Vi**2/hbar**3*1e-12
    # two-dimensional projection of adjacent-period candidate pair, not identified injector resonance
    BB=spectrum(r.TH,r.FIELD,r.MW,r.MB,r.OFFSET,round(r.L/.05));zz,V0,E,v,b,dx=BB;_,u,l,_=pairs(BB,.24,.29)[0];n=len(zz)//3;loc=(v[2*n:]**2).sum(axis=0);ids=[i for i in np.flatnonzero(loc>.55) if i!=u];i=min(ids,key=lambda i:abs(E[i]-E[u]));B=v[:,[u,i]];cent,U=np.linalg.eigh(B.T@(zz[:,None]*B));H=U.T@np.diag(E[[u,i]])@U
    return dict(q_m_inv=q,qs_m_inv=qs,ee_form=form,ee_opposite_spin_pair_ps=ee,ee_partner_sheet_m2=partner,IR_ps=ir,IR_rms_nm=delta*1e9,IR_corr_nm=Lc*1e9,impurity_sheet_ps=imp,impurity_form=Fi,adjacent_projection={'eigen_gap_meV':abs(E[u]-E[i])*1000,'centers_nm':cent.tolist(),'tunnel_meV':float(abs(H[0,1])*1000),'detuning_meV':float((H[1,1]-H[0,0])*1000)})

def integrated():
    d=np.load(r.D/'r2_hartree.npz');z=d['z_nm'];p=d['states'];dz=z[1]-z[0];gap=float(d['E_eV'][0]-d['E_eV'][1]);dip=abs(np.dot(p[:,0]*z,p[:,1]))*1e-9;Q=r.FIELD*r.L-gap;sig=(gap*e/hbar)*(e*dip)**2/(r.NR*epsilon_0*c*r.HWHM*e)
    Ts=np.arange(300,501,5);a=[]
    for T in Ts:
      rate=lo_thermal(p[:,0],p[:,1],dz,gap,T,r.MW,r.ELO,r.ES,r.EI,nquad=32,pad=8);a.append(rate[0]+rate[1])
    guides={N:slab(h*c/(gap*e),N*r.L*1e-9,3.2,3.05) for N in [20,30,40,50,60]}
    def op(T,N,am,ns,Om):
      G=guides[N]['gain_z_overlap'];AI=guides[N]['alpha_pert_cm'];aT=np.interp(T,Ts,a);dth=(AI+am)*100*r.L*1e-9/(G*sig*ns*1e15)
      def inv(s):
        p,j,*_=r.pop(s,Om,T,gap,Q,aT);return p[1]-p[2]
      if inv(0)>dth:
        hi=1.
        while inv(hi)>dth:hi*=2
        s=brentq(lambda s:inv(s)-dth,0,hi)
      else:s=0.
      p,j,*_=r.pop(s,Om,T,gap,Q,aT);I=e*ns*1e15*j*1e12*r.AREA;Pin=I*(N*r.FIELD*r.L+r.VC+r.RS*I);P=N*e*ns*1e15*1e12*r.AREA*gap*s*(p[1]-p[2])*am/(AI+am)
      return dict(T=float(T),N=N,am=am,ns=ns,Om=Om,I=I,J=I/r.AREA/1e7,P=P,Pin=Pin,WPE=P/Pin if Pin>0 else 0.,heat=Pin-P,G=G,AI=AI,aT=aT,s=s,margin=inv(0)-dth)
    rows=[]
    for N,am,ns,Om in itertools.product([20,30,40,50,60],[1,2,4,6,8,10,15,20],[1,2,3,4,5],[.3,.6,1.,1.5,2.]):
      kw=(N,am,ns,Om);f=lambda T:T-300-r.RTH*op(T,*kw)['heat'];bounds=[300,500]
      # only bracketed root, not all roots; verify slope locally, no claim of global thermal root enumeration
      if f(300)*f(500)>0:continue
      T=brentq(f,*bounds);v=op(T,*kw);v['res_K']=abs(f(T));v['slope']=(f(T+.001)-f(T-.001))/.002
      if v['J']<=5 and v['slope']>0:rows.append(v)
    rows.sort(key=lambda q:q['WPE'],reverse=True);r.table(r.D/'r2_integrated_grid.csv',rows)
    return dict(accepted=len(rows),best=rows[0],rate_table=[dict(T=int(T),down_LO_ps=float(x)) for T,x in zip(Ts,a)],gap_eV=gap,dip_nm=dip*1e9,sigma_m2=sig)
if __name__=='__main__':
    m=matrix_elements();print(m,flush=True);v=integrated();print('integrated',v['best'],flush=True);(r.D/'r2_interfaces.json').write_text(json.dumps({'matrix_elements':m,'integrated':v},indent=2))
