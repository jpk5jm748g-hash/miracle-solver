from pathlib import Path
import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; F=ROOT/'figures'; d=json.loads((D/'r08_exchange_certificate.json').read_text())
from fractions import Fraction
k=np.array([float(Fraction(x)) for x in d['best']['knots']]);old=json.loads((D/'r07_full_waveform_certificate.json').read_text());ko=np.array([float(Fraction(x)) for x in old['knots']])
fig,ax=plt.subplots(figsize=(7.1,3.15)); ax.plot(np.linspace(0,60,len(ko)),10*ko,'--',label='R07 feasible',lw=1.6); ax.plot(np.linspace(0,60,len(k)),10*k,label='R08 feasible',lw=2.1); ax.plot(np.linspace(0,60,len(k)),9.9*k,':',label='R08 guarded command',lw=1.6);ax.set(xlabel='Time (ns)',ylabel='Control voltage (mV)',ylim=(-.5,21));ax.grid(alpha=.22);ax.legend(loc='lower center',ncol=2,fontsize=8);fig.tight_layout();fig.savefig(F/'r08_waveform.pdf');plt.close(fig)
# Explicit interface and effective circuit schematic; not chip mask.
fig,ax=plt.subplots(figsize=(8.5,5.2));ax.set(xlim=(0,12),ylim=(0,7.4));ax.axis('off'); blue='#17466b'; green='#1d756c'; grey='#505b64'
def box(x,y,w,h,s,fc='#edf4f8',ec=blue,fs=9):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08,rounding_size=0.10',fc=fc,ec=ec,lw=1.25));ax.text(x+w/2,y+h/2,s,ha='center',va='center',fontsize=fs,color='#172c39')
def arr(x,y,X,Y,label='',dy=.15):
 ax.annotate('',(X,Y),(x,y),arrowprops=dict(arrowstyle='->',lw=1.25,color=grey));
 if label:ax.text((x+X)/2,(y+Y)/2+dy,label,ha='center',va='bottom',fontsize=7.8,color=grey)
box(.35,5.8,2.45,.85,'AWG + clock\n49 voltage knots');box(4.3,5.8,3.4,.85,'Bias / envelope transfer\n50-ohm reference plane');box(9.05,5.8,2.55,.85,'Calibration / FPGA\nphase, gain, detuning')
arr(2.8,6.22,4.3,6.22);arr(9.05,6.22,7.7,6.22);ax.add_patch(Rectangle((.35,1.05),11.25,4.1,fill=False,ls='--',lw=1.1,ec=blue));ax.text(.55,4.85,'Cryogenic quantum module (conceptual netlist)',fontsize=9,color=blue,weight='bold')
box(.9,3.05,2.6,1.1,'System S\ntransmon + XY/Z');box(4.55,3.05,2.9,1.1,'Tunable exchange coupler\nSQUID / bias port',fc='#e6f3ee',ec=green);box(8.5,3.05,2.6,1.1,'Memory M\ntransmon + XY/Z');arr(6,5.8,6,4.15,'flux / modulation',.06)
for l,r in [(3.5,4.55),(7.45,8.5)]:ax.plot([l,r],[3.6,3.6],color=grey,lw=1.7);ax.plot([(l+r)/2-.065,(l+r)/2-.065],[3.42,3.78],color=grey,lw=1.4);ax.plot([(l+r)/2+.065,(l+r)/2+.065],[3.42,3.78],color=grey,lw=1.4)
box(.9,1.55,2.6,.7,'S readout resonator');box(8.5,1.55,2.6,.7,'M readout resonator');arr(2.2,3.05,2.2,2.25);arr(9.8,3.05,9.8,2.25);box(4.35,1.55,3.3,.7,'Readout chain / ADC');arr(3.5,1.9,4.35,1.9);arr(8.5,1.9,7.65,1.9);ax.text(6,.45,'Target: 60 ns transfer, virtual phase correction, Bell/process tomography.\nElectrical and electromagnetic extraction required before layout release.',ha='center',fontsize=9,color=grey)
fig.tight_layout(pad=.3);fig.savefig(F/'r08_device_blueprint.pdf');plt.close(fig)
