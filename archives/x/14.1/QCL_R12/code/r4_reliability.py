"""Exact finite-rate perturbation budget, conditional hazard requirement and cooling bound."""
import json,math
import sympy as s
from fractions import Fraction as F
from r4_thermal_design import D,guide,LP
from scipy.constants import h,e,k as kB
R=lambda x:s.Rational(float(x))

def norm1(A):return max(sum(abs(A[i,j]) for i in range(A.rows)) for j in range(A.cols))
if __name__=='__main__':
    cases=json.loads((D/'r3_opt_cases.json').read_text());opt=json.loads((D/'r4_continuous.json').read_text());N=opt['best']['N'];w=opt['best']['width_um']*1e-6;x=s.Rational(opt['best']['alpha_out_exact']);out=[]
    for v in cases:
        m=v['nstates'];Q=s.zeros(m);a,b=v['chosen']['a'],v['chosen']['b'];
        for aa,bb,d,g,lf,lb,rf,rb in v['edge_table']:
            aa,bb=int(aa),int(bb);f=R(lf)+R(rf);r=R(lb)+R(rb)
            if aa!=bb:Q[bb,aa]+=f;Q[aa,aa]-=f;Q[aa,bb]+=r;Q[bb,bb]-=r
        A=Q.copy();A[-1,:]=s.ones(1,m);p=A.inv()*s.Matrix([0]*(m-1)+[1]);Z=(Q+p*s.ones(1,m)).inv();normQ=norm1(Q);normZ=norm1(Z);C=R(v['chosen']['sigma'])*R(4.5e14)/(R(27.09e-9)*100);loss=R(float(guide(w,N*float(LP),v['chosen']['gap_eV']*e/h)))+x;g0=C*(p[a]-p[b]);dC=C/s.Integer(20);dL=loss/10
        wrow=s.zeros(1,m);wrow[0,a]=1;wrow[0,b]=-1;rrow=wrow*Z;B=max(sum(Q[i,j]*abs(rrow[0,i]-rrow[0,j]) for i in range(m) if i!=j) for j in range(m));d0=p[a]-p[b];budget=(d0-(loss+dL)/(C-dC))/B;margin=(C-dC)*(d0-B*s.Rational(1,100))-(loss+dL)
        out.append(dict(T=v['T_K'],Q_norm_ps=float(normQ),inverse_norm_ps=float(normZ),dark_gain_cm=float(g0),loss_cm=float(loss),relative_rate_budget=float(budget),pair_sensitivity=float(B),margin_at_1pct_rates_5pct_gain_coeff_10pct_loss=float(margin),budget_exact=str(budget)))
    b=opt['best'];T=b['T_high'];J=b['J_high_kAcm2'];T0=150.;J0=2.;# hazard at reference, illustrative only
    fac=max((J/J0)**n*math.exp(Ea*e/kB*(1/T0-1/T)) for Ea in [.5,1.2] for n in [1.,3.]);req=-math.log(.99)/(10000*fac)
    eta_lo=opt['lower'];eta_hi=b['eta_best'];cold=77.;ambient=300.;cop=cold/(ambient-cold);cool=lambda eta:eta/(1+(1-eta)/cop)
    result=dict(rate_budgets=out,hazard_example=dict(Tmax_K=T,Jmax_kAcm2=J,reference_T_K=T0,reference_J_kAcm2=J0,Ea_range_eV=[.5,1.2],current_exponent_range=[1,3],target_survival=.99,target_hours=10000,max_hazard_multiplier=fac,required_reference_hazard_per_hour_at_most=req),cooling=dict(Carnot_COP=cop,system_upper_at_worst_chip_WPE=cool(eta_lo),system_upper_at_best_chip_WPE=cool(eta_hi),ambient_K=ambient,sink_K=cold))
    (D/'r4_reliability.json').write_text(json.dumps(result,indent=2));print(result)
