#!/usr/bin/env python3
"""Exact rational common-port harmonic filter bounds, R06 rate budget, and nominal reflection diagnostic."""
from pathlib import Path
from fractions import Fraction as F
import json,numpy as np
P=Path(__file__).resolve().parent
s=(P/'r04_bus.py').read_text().split('bounds=[ceiling')[0];ns={'__file__':str(P/'r04_bus.py')};exec(s,ns)
rows=ns['rows'];base=json.load(open(P/'r06_budget.json'));out=[]
# Notch inductance is a DESIGN variable; retain all the other cell parameters.
for L in ['8e-9','2e-9','1e-9','5e-10','2e-10']:
 ns['Ln']=F(L)
 for R in ['.005','.001','.0005']:
  v=ns['ceiling'](10000000,100000,R)
  v['Ln_H']=L;v['Cn_F_nominal']=1/((2*np.pi*5e9)**2*float(L));out.append(v)
# nominal transfer comparison using exact same readout tuning/cell parameters, but R/L changed.
Cc=np.array([float(x['Cqr_fF'])*1e-15 for x in rows]);Cp=np.array([float(x['Cport_fF'])*1e-15 for x in rows]);Cg=np.array([float(x['Cground_pF'])*1e-15*1000 for x in rows]);Lr=np.array([float(x['Lr_nH'])*1e-9 for x in rows]);C=Cg+Cc+Cp;f0=1/(2*np.pi*np.sqrt(Lr*C));z=((np.arange(4096)[:,None]>>np.arange(12))&1)*2-1;Lz=1/(C[None,:]*(2*np.pi*(f0[None,:]+z*1.4880952380952384e6))**2);fo=np.array(json.load(open(P/'r04_bus.json'))['tones_GHz'])*1e9

def S(L,R):
 W=2*np.pi*fo;X=W*L-(2*np.pi*5e9)**2*L/W;B=W[:,None,None]*C[None,None,:]-1/(W[:,None,None]*Lz[None,:,:]);Y=1/(R+1j*X[:,None])+1j*np.sum(W[:,None,None]*Cp[None,None,:]-(W[:,None,None]*Cp[None,None,:])**2/B,axis=2);return (1-50*Y)/(1+50*Y)
a=S(8e-9,.005)
for v in out:
 b=S(float(v['Ln_H']),v['Rmax_ohm']);d=np.max(abs(b-a));v['max_nominal_carrier_reflection_change']=float(d)
 v['combined_drive_plus_filter_rate_s_inv']=float(v['ceiling_s_inv']+2*np.pi*10)
 v['margin_for_other_rate_s_inv']=float(100-v['combined_drive_plus_filter_rate_s_inv'])
# exact acceptance budgets, no hardware membership
p=F('0.000527578273268');tg=F('480e-9');tr=F('579.155e-9');r=F(100);Tphi=F('.02');b=(F('.01')-p-48*r*(tg+tr)-48*tg/(2*Tphi))/144
result=dict(rows=out,edge_error_budget_eta_0p5=float(b),edge_error_budget_fraction=str(b),control_line_rate_s_inv=2*np.pi*10,remaining_rate_s_inv=100-2*np.pi*10,scope='Exact rational conductance upper ceilings for modified lumped filter, nominal carrier reflection change floating point; no certification of new receiver or actual material implementation.')
(P/'r07_filter.json').write_text(json.dumps(result,indent=2));print('edge budget',float(b));print([(v['Ln_H'],v['Rmax_ohm'],v['ceiling_s_inv'],round(v['max_nominal_carrier_reflection_change'],5),round(v['margin_for_other_rate_s_inv'],3)) for v in out])
