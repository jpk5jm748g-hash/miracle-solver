import numpy as np,json
from scipy.integrate import trapezoid
from pathlib import Path
B=Path(__file__).resolve().parents[1]/'data'
r=json.load(open(B/'oscillator.json'));a=np.loadtxt(B/'oscillator_trace.csv',delimiter=',',skiprows=1);t=a[:,0];v=a[:,1]-r['bias_supply_V']; f=r['frequency_THz']; dur=t[-1]-t[0];P=[]
for n in range(1,21):
    c=trapezoid(v*np.exp(-2j*np.pi*n*f*t),t)/dur;P.append(float(2*r['Gr_mS']*abs(c)**2*1e3))
json.dump({'harmonic_port_power_uW':P,'fundamental_fraction':P[0]/(r['port_mW']*1e3),'voltage_THD_2_to_20':float(np.sqrt(sum(P[1:])/P[0]))},open(B/'harmonics.json','w'),indent=2)
