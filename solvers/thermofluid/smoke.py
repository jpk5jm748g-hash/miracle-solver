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
