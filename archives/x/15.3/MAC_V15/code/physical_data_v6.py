"""Literature-conditioned bounds; no invented physical reaction rates.
All exact stoichiometry arithmetic uses fractions. Property correlations and
Eyring inversions are floating-point estimates, not interval certificates.
"""
from fractions import Fraction as F
from pathlib import Path
import json, math
ROOT=Path(__file__).resolve().parents[1]
phiK, phiCO = F('0.71'), F('0.62')
Klo,Khi = F('0.67'),F('0.75')
Clo,Chi = F('0.59'),F('0.65')
# Closed oxygen ledger with no other oxygen feed, net CO, same conditions.
nom=1-phiCO/phiK
upper=1-Clo/Khi
phi_max=Khi-Clo
assert nom==F(9,71) and upper==F(16,75) and phi_max==F(4,25)
assert 1-Chi/Klo >= 0
h=6.62607015e-34;c=299792458;NA=6.02214076e23;kb=1.380649e-23;R=kb*NA
E=h*c*NA/(313e-9)/1000
# NIST-hosted Klein et al. 2019, tables 2--4, saturation correlations
T=341.15
eta_coef=[-19.4144,21839.8,-10499300,2362790000,-197840000000]
def eta(T): return math.exp(sum(a/T**i for i,a in enumerate(eta_coef))) # mPa s

def sigma(T):
    x=1-T/617.70
    return 44.14*x**1.26*(1+.7697*math.sqrt(x)-.7197*x) # mN/m
rho=706.98+(687.34-706.98)*(T-323.15)/25
hvap=74.38*math.exp(-.3238*T/617.4)*(1-T/617.4)**.3238
# Viscosity and surface tension correlations checked against adjacent table points.
props=[{'T_K':t,'eta_measured_mPa_s':mu,'eta_correlation_mPa_s':eta(t),'sigma_measured_mN_m':s,'sigma_correlation_mN_m':sigma(t)} for t,mu,s in [(323.15,.6091,20.61),(348.15,.4636,18.75)]]
# Raineri et al. SI section 4.3, citing Fischer 1994; room temperature.
# No uncertainty or exact T for these tabulated values established here.
rates={'hexane':8.3e5,'methanol':4.2e5,'acetonitrile':1.4e5}
kin={k:{'k_s^-1':v,'mean_lifetime_us':1e6/v,'apparent_Eyring_kJ_mol_at_298_15_K_unit_transmission':R*298.15*math.log(kb*298.15/h/v)/1000} for k,v in rates.items()}
# Identifiability witnesses: normalized controls b,a, arbitrary baseline m.
# A pair of admissible branching generators with identical axes, opposite mixed effects.
for m in [F(0),F(1,9),F(1,2),F(9,10),F(1)]:
    for b in [F(0),F(1,2),F(1)]:
        for a in [F(0),F(1,2),F(1)]:
            p=m+b*a*m*(1-m);q=m-b*a*m*(1-m)
            assert 0<=q<=p<=1
            if a*b==0: assert p==q==m
# Distinct metric: target-only mass fraction at stoichiometric molar yield one.
res={'status':'conditional oxygen ledger; correlation estimates; no actual combined-control data',
 'quantum_yields':{'nominal_target_upper_fraction_per_consumed':str(nom),'reported_box_target_upper_fraction_per_consumed':str(upper),'reported_box_target_quantum_yield_upper':str(phi_max),'nominal_target_quantum_yield_upper':str(phiK-phiCO)},
 'photon_kJ_mol':E,'conditional_min_absorbed_photon_kJ_mol_target_nominal':E/float(phiK-phiCO),'conditional_min_absorbed_photon_kJ_mol_target_reported_box':E/float(phi_max),
 'ideal_target_only_mass_fraction':86.1323/142.2386,
 'decane_at_341_15_K':{'rho_linear_interpolation_kg_m3':rho,'eta_saturation_correlation_mPa_s':eta(T),'sigma_saturation_correlation_mN_m':sigma(T),'Hvap_correlation_kJ_mol':hvap,'kinematic_viscosity_m2_s':eta(T)*1e-3/rho,'pressure_fit_valid':False,'adjacent_point_check':props},
 'decarbonylation':kin,'hexane_over_acetonitrile_rate_ratio':rates['hexane']/rates['acetonitrile'],'alternative_acetonitrile_secondary_value_s^-1':1.9e5,
 'universal_loss_ratio_requirements':{str(y):str((1-y)/y) for y in [F(99,100),F(999,1000),F(9999,10000),F(999999,1000000)]},
 'identifiability_tests':'PASS exact rational grid; proofs in manuscript'}
(ROOT/'results'/'physical_data_v6.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
