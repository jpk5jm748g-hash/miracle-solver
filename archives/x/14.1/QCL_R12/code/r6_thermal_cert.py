"""Exact piecewise-affine electrothermal certificate from R6 mid-IR node data.
Fractions certify rounded node values, not the underlying continuous transport model.
"""
from fractions import Fraction as F
import json
from r3 import D
R=lambda x:F(str(x))
def run(rows):
    rows=sorted(rows,key=lambda x:x['T_K']);good=[r for r in rows if 'error' not in r and r['stim_ps']>0 and r['J_kAcm2']<=5 and r['poisson_defect_V']<2e-8 and r['match_min']>.95];assert good
    temps=[F(r['T_K']) for r in good];assert all(b-a==25 for a,b in zip(temps,temps[1:]));assert len(temps)>=2
    pin=[R(r['Pin_area_Wm2']) for r in good];pout=[R(r['Pout_area_Wm2']) for r in good];H=[a-b for a,b in zip(pin,pout)];J=[R(r['J_kAcm2']) for r in good];m=[R(r['darkgain_cm'])-R(r['loss_cm']) for r in good];assert min(H)>0 and min(m)>0
    t=F(3588,10**9);R0=t/48+F(1,200000000);R1=t/24+F(1,20000000)
    slope=max((b-a)/(v-u) for a,b,u,v in zip(H,H[1:],temps,temps[1:]));eta=[b/a for a,b in zip(pin,pout)];decreasing=all(b<a for a,b in zip(eta,eta[1:]));
    def cell(Ts,r):
        f=[T-Ts-r*q for T,q in zip(temps,H)];
        if not f[0]<=0<=f[-1]:return None
        i=next(i for i in range(len(f)-1) if f[i]<=0<=f[i+1]);z=-f[i]/(f[i+1]-f[i]);T=temps[i]+z*(temps[i+1]-temps[i]);P=pin[i]+z*(pin[i+1]-pin[i]);O=pout[i]+z*(pout[i+1]-pout[i]);assert T-Ts==r*(P-O);return dict(T_exact=str(T),T_K=float(T),eta_exact=str(O/P),eta=float(O/P),Pout_Wm2=float(O),J_kAcm2=float(J[i]+z*(J[i+1]-J[i])))
    sinks=[]
    for s in [250,275,300]:
        a=max(F(0),(temps[0]-s)/H[0]);b=(temps[-1]-s)/H[-1];assert b>0
        screens=[]
        for name,lo,hi in [('R5 assumed full range',R0,R1),('improved illustrative range',F(2,10**8),F(5,10**8))]:
            strict=1-hi*max(F(0),slope)>0;ok=strict and a<=lo<=hi<=b;vals=[cell(F(s),r) for r in [lo,hi]] if strict else [None,None];screens.append(dict(name=name,R_low=float(lo),R_high=float(hi),stable_slope_lower=float(1-hi*max(F(0),slope)),full_range_certified=ok,endpoint_roots=vals))
        sinks.append(dict(T_sink_K=s,R_min=float(a),R_max=float(b),R_min_exact=str(a),R_max_exact=str(b),screens=screens))
    out=dict(ns=rows[0]['ns_m2'],all_nodes=len(rows),qualified_nodes=len(good),T_interval=[int(temps[0]),int(temps[-1])],max_heat_slope=float(slope),eta_strict_decreasing=decreasing,original_R_range=[float(R0),float(R1)],original_sink_interval=[float(temps[0]-R0*H[0]),float(temps[-1]-R1*H[-1])],sinks=sinks)
    # If both temperatures and resistances may vary over a rectangle, monotone equilibrium gives corner extrema.
    # For improved R range, optimize over Ts in [250,300] subject to both roots qualified, and decreasing efficiency.
    lo,hi=F(2,10**8),F(5,10**8);slo=max(F(250),temps[0]-lo*H[0]);shi=min(F(300),temps[-1]-hi*H[-1]);
    if slo<=shi and 1-hi*max(F(0),slope)>0 and decreasing:
        out['improved_robust_optimum']=dict(sink_min_exact=str(slo),sink_max_exact=str(shi),optimal_sink_K=float(slo),worst=cell(slo,hi),best=cell(slo,lo),proof='monotone root in sink and resistance; strict decreasing ratio on each segment')
    return out
if __name__=='__main__':
    raw=json.loads((D/'r6_midthermal.json').read_text());out=[]
    for ns in sorted(set(r['ns_m2'] for r in raw)):
        rows=[r for r in raw if r['ns_m2']==ns]
        if len(rows)==9 and not any('error' in r for r in rows):out.append(run(rows))
    (D/'r6_thermal_cert.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
