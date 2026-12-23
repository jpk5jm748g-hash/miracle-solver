"""Offline complex-admittance correction. Does not actuate equipment."""
import cmath, json
from pathlib import Path

def correct(I,V,Yin,e=1e-4,dY=1e-11,Zmax=1e6,Ymax=3.305715e-9,topology_verified=False):
    if not topology_verified:
        return {"status":"UNRESOLVED: independently verify no unmodeled bypass and calibrate complex ports"}
    if V==0 or I==0 or e<0 or e>=1 or dY<0 or Zmax<=0 or Ymax<0:
        return {"status":"UNRESOLVED: zero or invalid calibration"}
    if abs(Yin)>Ymax+dY:
        return {"status":"UNRESOLVED: shunt specification exceeded"}
    y=I/V-Yin
    u=2*e/(1-e)*(1+Zmax*Ymax)+Zmax*dY
    if u>=1 or y==0:
        return {"status":"UNRESOLVED: inverse not certified"}
    z=1/y
    return {"status":"MODEL_BOUND_ONLY", "Z_ohm":[z.real,z.imag],"relative_error_upper":u/(1-u),"validity":"independent bounds on true Z and Yin, relative complex errors and verified topology required"}

if __name__=='__main__':
    Y=1e-10+1j*2*3.141592653589793*17*30e-12
    checks=[]
    for Z in [100,1000,1e6,1e5+2e5j]:
        V=.01/(1+100000*(1/Z+Y)); I=V*(1/Z+Y)
        r=correct(I,V,Y,topology_verified=True); est=complex(*r['Z_ohm']); assert abs(est-Z)/abs(Z)<1e-12
        rp=correct(I*(1+1e-4),V*(1-1e-4),Y+1e-11,topology_verified=True)
        er=abs(complex(*rp['Z_ohm'])-Z)/abs(Z);assert er<rp['relative_error_upper']
        checks.append({'true_Z':[complex(Z).real,complex(Z).imag],'nominal':r,'perturbed_error':er})
    assert correct(1,1,0)['status'].startswith('UNRESOLVED')
    print(json.dumps({'selftest':'PASS synthetic only','checks':checks},indent=2))
