import sys,subprocess,importlib.util,json
if importlib.util.find_spec('CoolProp') is None:
    subprocess.run([sys.executable,'-m','pip','install','CoolProp','--disable-pip-version-check','--retries','0','--timeout','10','-q'],check=True,timeout=60)
import CoolProp
from CoolProp.CoolProp import PropsSI
T=341.15;P=101325.;f='HEOS::Decane'
v={k:PropsSI(k,'T',T,'P',P,f) for k in ['D','A','Cpmass','Cvmass','V','L','ISOTHERMAL_COMPRESSIBILITY','ISOBARIC_EXPANSION_COEFFICIENT']}
v['surface_tension']=PropsSI('I','T',T,'Q',0,f)
v['vapor_pressure']=PropsSI('P','T',T,'Q',0,f)
print('RESULT '+json.dumps(dict(version=CoolProp.__version__,T_K=T,P_Pa=P,properties=v)),flush=True)
