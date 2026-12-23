"""Ideal nondispersive periodic-slab pulse design (no device solver or material claim)."""
from pathlib import Path
import json, math
import mpmath as mp
from scipy.constants import c,hbar,e,epsilon_0,mu_0
mp.mp.dps=65
m=mp.mpf('510998.95')
def design(K_eV,n,b,r):
    K=mp.mpf(str(K_eV)); p=mp.sqrt(K*(K+2*m)); p1=mp.sqrt((K-1)*(K-1+2*m)); Q=p-p1
    delta=mp.sqrt(m*m+(p-2*Q)**2)-m-K+2
    omega=e/hbar; k0=omega/c; q=float(Q)*e/(hbar*c)
    assert 1<q/k0<n
    u=math.sqrt(n*n*k0*k0-q*q); chi=math.sqrt(q*q-k0*k0); a=math.atan(n*n*chi/u)/u
    IH=a+math.sin(2*u*a)/(2*u)+math.cos(u*a)**2/chi
    E=float(K+m); E1=E-1; mf=float(m); alpha=math.sqrt((E+mf)*(E1+mf)/(4*E*E1))*(float(p)/(E+mf)+float(p1)/(E1+mf))
    G=e*c*alpha*chi*math.sqrt(hbar*omega/(2*mu_0*IH))*math.cos(u*a)*math.exp(-chi*b)/(hbar*omega*omega*epsilon_0)
    v=float(p)/E*c; dr=float(delta)*e/hbar; period=2*math.pi/q
    L=math.ceil((math.pi*v/(2*r*dr))/period)*period; W=4*G*G*L/(math.pi**2*v*v); g=G/math.sqrt(W*L)
    assert abs(g*L/v-math.pi/2)<1e-12 and g/dr<=r*(1+1e-12)
    return dict(K_eV=K_eV,index=n,photon_eV=1,gap_nm=b*1e9,target_r=r,q_over_k0=q/k0,a_nm=a*1e9,decay_nm=1e9/chi,period_nm=period*1e9,L_m=L,W_m=W,g_rad_s=g,actual_r=g/dr,pulse=g*L/v,T_s=L/v,recoil_eV=float(delta))
if __name__=='__main__':
    data={'scope':'Formal slab periodic cell and frozen collinear point-current vertex; geometric scale estimates, not a realizable isolated mode, not measured or interval-enclosed.', 'examples':[design(100,60,2e-9,.002),design(200000,2,50e-9,.002)]}
    out=json.dumps(data,indent=2)+'\n'; (Path(__file__).resolve().parent/'ideal_slab_design.json').write_text(out);print(out,end='')
