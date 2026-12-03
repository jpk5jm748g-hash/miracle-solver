"""Public reference fluid properties and generic polynomial sanity test.
No private research parameters or unpublished manuscript contents.
"""
import json, platform
import CoolProp
from CoolProp.CoolProp import PropsSI
import z3
rows=[]
for t in [293.15,333.15,373.15]:
    p=PropsSI("P","T",t,"Q",0,"Water")
    row={"T_K":t,"p_Pa":p,"rho_l":PropsSI("D","T",t,"Q",0,"Water"),"rho_v":PropsSI("D","T",t,"Q",1,"Water"),"sigma":PropsSI("surface_tension","T",t,"Q",0,"Water"),"mu_l":PropsSI("V","T",t,"Q",0,"Water"),"k_l":PropsSI("L","T",t,"Q",0,"Water"),"h_fg":PropsSI("H","T",t,"Q",1,"Water")-PropsSI("H","T",t,"Q",0,"Water")}
    assert row["rho_l"]>row["rho_v"]>0 and row["sigma"]>0 and row["h_fg"]>0
    rows.append(row)
# Generic positive-definite quadratic sanity test (not a research theorem).
a,b,x,y=z3.Reals("a b x y")
s=z3.Solver(); s.add(a>0,b>0,z3.Or(x!=0,y!=0),a*x*x+b*y*y<=0)
assert s.check()==z3.unsat
print(json.dumps({"python":platform.python_version(),"coolprop":CoolProp.__version__,"z3":z3.get_version_string(),"polynomial_test":"unsat","water_reference":rows},sort_keys=True))

# Public temperature-grid consistency, not a device or private design.
grid=[]
for i in range(51):
    T=331.15+i/10
    p=PropsSI("P","T",T,"Q",0,"Water")
    rho_l=PropsSI("D","T",T,"Q",0,"Water"); rho_v=PropsSI("D","T",T,"Q",1,"Water")
    hfg=PropsSI("H","T",T,"Q",1,"Water")-PropsSI("H","T",T,"Q",0,"Water")
    eps=0.0001
    dp=(PropsSI("P","T",T+eps,"Q",0,"Water")-PropsSI("P","T",T-eps,"Q",0,"Water"))/(2*eps)
    clap=hfg/(T*(1/rho_v-1/rho_l))
    grid.append(dict(T_K=T,p_Pa=p,rho_l=rho_l,rho_v=rho_v,h_fg=hfg,k_l=PropsSI("L","T",T,"Q",0,"Water"),mu_l=PropsSI("V","T",T,"Q",0,"Water"),sigma=PropsSI("surface_tension","T",T,"Q",0,"Water"),clapeyron_relative_error=abs(dp/clap-1)))
assert max(r["clapeyron_relative_error"] for r in grid)<1e-5
print("WATER_GRID_JSON "+json.dumps({"grid":grid,"extrema":{k:[min(r[k] for r in grid),max(r[k] for r in grid)] for k in grid[0]}},sort_keys=True))

# Saturated water internal-energy reference, with no proprietary device inputs.
sat=[]
for i in range(41):
    T=332.95+i*.01
    row=[T,PropsSI("P","T",T,"Q",0,"Water")]
    for Q in (0,1):
        row.extend(PropsSI(k,"T",T,"Q",Q,"Water") for k in ("D","U","H"))
    sat.append(row)
print("SAT_ENERGY_JSON "+json.dumps(sat))
