"""Direct evaluation of derived analytic expressions; no numerical eigensolver or DFT.
H2+ clamped nuclei: exact 1s integrals, two-dimensional Ritz upper bounds.
Uniform ideal gas: thermodynamic limit at T=0; exchange term is a HF trial result.
"""
import math, csv, json, pathlib
hbar=1.054571817e-34; me=9.1093837139e-31; a0=5.29177210544e-11; eV=1.602176634e-19; Eh=27.211386245981

def calculate():
    gas=[]; mol=[]
    for rs in [0.8,1.,1.2,1.5,2.,3.]:
        n=3/(4*math.pi*(rs*a0)**3)
        ef=hbar**2*(3*math.pi**2*n)**(2/3)/(2*me)
        p=2*n*ef/5
        ex=-3/(4*math.pi)*(9*math.pi/4)**(1/3)/rs*Eh
        px=n*ex*eV/3
        gas.append(dict(rs=rs, density_m3=n, EF_eV=ef/eV, Pkin_GPa=p/1e9, Kkin_GPa=5*p/3e9, Ex_eV=ex, P_HF_GPa=(p+px)/1e9))
    for R in [0.75,1.,1.5,2.,2.5,3.,4.,6.]:
        S=math.exp(-R)*(1+R+R*R/3)
        J=-1/R+math.exp(-2*R)*(1+1/R)
        K=-math.exp(-R)*(1+R)
        Haa=-.5+J; Hab=-.5*S+K
        eg=(Haa+Hab)/(1+S)+1/R
        eu=(Haa-Hab)/(1-S)+1/R
        mol.append(dict(R_bohr=R, Eg_Ha=eg, Eu_Ha=eu, splitting_eV=(eu-eg)*Eh, lower_bound_Ha=-2+1/R))
    assert all(r['Pkin_GPa']>0 and r['Kkin_GPa']>0 for r in gas)
    assert all(r['Eu_Ha']>r['Eg_Ha']>=r['lower_bound_Ha'] for r in mol)
    return gas,mol

def main():
    out=pathlib.Path(__file__).resolve().parent
    gas,mol=calculate()
    for name, rows in [('ideal_gas',gas),('H2plus_Ritz',mol)]:
        with (out/(name+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(json.dumps(dict(ideal_gas=gas,H2plus_Ritz=mol),indent=2))
if __name__=='__main__': main()
