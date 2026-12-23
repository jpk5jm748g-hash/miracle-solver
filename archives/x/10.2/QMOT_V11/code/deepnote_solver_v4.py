"""Deepnote notebook content; submitted but execution denied by parallel-project quota."""
import json, math, hashlib, io
from scipy.optimize import brentq
from scipy.constants import h, hbar, c, epsilon_0, k
import numpy as np
# All rates in MHz (angular rates divided by 2*pi).
i=0.1; W=5.0; fp=c/1550e-9-5e9; kp=2*math.pi*0.2e6
def solve(g0,P):
    j=g0*math.sqrt(P/(h*fp*kp))/1e6
    y=j*j; w=W*W
    def f(a): return a-2*i-2*i*(y+w)/a**2-(y-w)**2/a**3
    a=max(brentq(f,i,max(100.,10*(j+W+i)),xtol=1e-12),math.sqrt(max(0,y-w/2)))
    D0=(a*a+y)**2; D1=(a*a+y-w)**2+4*a*a*w
    eta=4*(a-i)**2*y/max(D0,D1)
    return dict(g0_Hz=g0, cold_W=P,j_MHz=j,a_MHz=a,eta=eta,escape=1-i/a,edge_derivative_equation=f(a),pure_loss_Q=max(0,math.log2(eta/(1-eta))))
rows=[solve(g,P) for g in (1000.,13460.,30000.) for P in (1e-9,1e-8,1e-7,1e-6)]
R=30e-6; w=0.5e-6; d=0.6e-6; er=28; n=2.14; r=30e-12; fm=5e9
V=2*2*math.pi*R*w*d
C=epsilon_0*er*V/d**2
E=math.sqrt(h*fm/(2*epsilon_0*er*V))
g=(math.sqrt((fp+fm)*fp)*n*n*r*E/2)
print(json.dumps(dict(rows=rows,ideal_capacitor=dict(volume_um3=V*1e18,capacitance_fF=C*1e15,inductance_nH=1/((2*math.pi*fm)**2*C)*1e9,zero_point_V_m=E,g0_Hz=g,heat_for_V2_W=h*fp*kp*(10.6066e6/g)**2)),indent=2))
# Source-data retrieval audit (separate notebook block)
import urllib.request, hashlib, io, json
try:
    import pandas as pd
    files={"fig_3_data.xlsx":"484b573d6d794629b67af636de95f06a","supp_fig_3.xlsx":"23a7ee446bf156a1a3faa426766053c6"}
    for name,digest in files.items():
        try:
            url="https://zenodo.org/records/14743912/files/"+name+"?download=1"
            with urllib.request.urlopen(url,timeout=15) as f: raw=f.read()
            assert hashlib.md5(raw).hexdigest()==digest, "MD5 mismatch"
            x=pd.ExcelFile(io.BytesIO(raw))
            print(name,"MD5 verified",digest)
            for sheet in x.sheet_names:
                df=pd.read_excel(x,sheet_name=sheet,header=None)
                print(sheet,df.shape,df.head(5).to_string(index=False,header=False))
        except Exception as e: print(name,type(e).__name__,str(e))
except Exception as e: print(type(e).__name__,str(e))
