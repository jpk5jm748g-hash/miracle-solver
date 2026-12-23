import math, json, csv
from pathlib import Path
# Synthetic three-level model, energies in eV, lengths cm, powers W.
k=8.617333262145e-5
E0=1.25; d=0.035; Ep=E0-d; Ef=E0-0.25*d
q=0.999; e=0.9; eta=q*e/(1-q*(1-e))
a0=2.; b=0.0002; L=0.5; m=0.001; Pin=20.
sigma=5.670374419e-8; A=1.5e-4; eps=0.01; G=1e-5; Th=300.; load=0.001
def active(T): return a0/(1+math.exp(d/(k*T)))
def optical(T):
    r=active(T); return eta*Ef/Ep*r/(r+b)-1
def ring(T, coupling=None):
    r=active(T); D=-math.expm1(-(r+b)*L); w=(1-D)*m
    loss=D+w
    c=loss if coupling is None else coupling
    B=c/(1-math.sqrt((1-c)*(1-loss)))**2
    fr=B*D; fw=B*w; refl=(math.sqrt(1-c)-math.sqrt(1-loss))**2/(1-math.sqrt((1-c)*(1-loss)))**2
    return fr,fw,refl,c
def heat(T): return load+G*(Th-T)+eps*sigma*A*(Th**4-T**4)
def net(T,c=None): return Pin*ring(T,c)[0]*optical(T)-heat(T)
def bisect(f,a,b):
    assert f(a)<0<f(b)
    for _ in range(80):
        mid=(a+b)/2
        if f(mid)>0:b=mid
        else:a=mid
    return (a+b)/2
def C(T): return 0.3*T**3/(T**3+100**3)
def time(target,N,c=None):
    h=(300-target)/N
    return h*sum(C(target+(i+0.5)*h)/net(target+(i+0.5)*h,c) for i in range(N))
def main():
    pstar=b/(a0*(eta*Ef/Ep-1))
    mat=d/(k*math.log((1-pstar)/pstar))
    root=bisect(net,50,300); c100=ring(100)[3]
    fixed=bisect(lambda T:net(T,c100),50,300)
    rows=[]
    for T in [300,200,150,100,90,80]:
        f,w,R,c=ring(T); cool=Pin*f*optical(T)
        rows.append([T,active(T),optical(T),f,c,cool,heat(T),cool-heat(T)])
    maxres=max(abs(sum(ring(T,c)[:3])-1) for T in range(50,301) for c in [None,c100,0.01,0.1])
    assert maxres<1e-10
    assert abs(optical(mat))<1e-12
    # Exact decimal bracket endpoints, signs checked in high precision separately.
    result=dict(eta=eta,Ep=Ep,Ef=Ef,mat=mat,loaded_root=root,fixed_root=fixed,c100=c100,rows=rows,t100=[time(100,2000),time(100,4000),time(100,8000)],t90=[time(90,2000),time(90,4000),time(90,8000)],max_ledger_residual=maxres,radiative_100_to_80=sigma*A*(100**4-80**4))
    Path('results.json').write_text(json.dumps(result,indent=2)+'\n')
    with open('sweep.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['T_K','alpha_r_cm-1','eta_cool','adaptive_cold_absorption','adaptive_coupling','adaptive_cooling_W','heat_load_W','adaptive_net_W','fixed_net_W','single_pass_net_W'])
        for i in range(1001):
            T=50+i*.25; fr,fw,R,c=ring(T); D=-math.expm1(-(active(T)+b)*L)
            w.writerow([T,active(T),optical(T),fr,c,Pin*fr*optical(T),heat(T),net(T),net(T,c100),Pin*D*optical(T)-heat(T)])
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
