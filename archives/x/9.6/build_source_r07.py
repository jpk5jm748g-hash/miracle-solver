"""Conceptual source-bank and qualification drawing; not manufacturer wiring or CAD release."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
R=Path(__file__).resolve().parent
fig, ax=plt.subplots(figsize=(12,7.3));ax.set_xlim(0,12);ax.set_ylim(0,7.3);ax.axis('off')
fig.patch.set_facecolor('white')
navy='#16334a'; teal='#096b70'; grey='#57656f'; gold='#a76414'; blue='#dcebf3'
def box(x,y,w,h,title,sub='',color=navy,fill='white',fs=10):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.045,rounding_size=.08',ec=color,fc=fill,lw=1.4))
    ax.text(x+w/2,y+h*.66,title,ha='center',va='center',fontsize=fs,fontweight='bold',color=color)
    if sub:ax.text(x+w/2,y+h*.29,sub,ha='center',va='center',fontsize=8.2,color=grey,linespacing=1.2)
def arr(x1,y1,x2,y2,color=navy,ls='-',rad=0):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=11,color=color,lw=1.35,linestyle=ls,connectionstyle=f'arc3,rad={rad}'))
ax.text(.35,7.05,'ICO R07  |  Heralded source-bank upgrade',fontsize=19,fontweight='bold',color=navy)
ax.text(.35,6.7,'Functional optical / timing interface  •  nominal 1550 nm  •  32-leaf example',fontsize=10.5,color=grey)
# Top row classical control
box(.45,5.05,2.1,1.05,'Fixed master clock','Independent trials\nfixed timeout',teal,'#eff8f6')
box(3.0,5.05,2.65,1.05,'Herald controller','Earliest/lowest-index valid\nherald; no gate-label input',teal,'#eff8f6')
box(6.1,5.05,2.1,1.05,'Selector drive','5-stage address\nroute / settle / latch',teal,'#eff8f6')
box(9.0,5.05,2.45,1.05,'Isolated oracle control','Hidden A,B settings\nfixed settle schedule',gold,'#fff5e8')
arr(2.55,5.58,3.0,5.58,teal);arr(5.65,5.58,6.1,5.58,teal);arr(2.55,5.95,9.0,5.95,grey,'--',-.10)
# optical row
box(.45,3.15,2.15,1.3,'Source bank','32 candidate modules\nherald + signal ports',navy,blue)
box(3.1,3.15,2.05,1.3,'Signal buffers','Matched optical delay\nloss included in q',navy,blue)
box(5.65,3.15,2.2,1.3,'Binary selector tree','5 optical stages\nselected leaf only',navy,blue)
box(8.35,3.15,3.1,1.3,'R05 / R06 switch','Input-plane mode match\nshared A,B → four detectors',navy,blue)
for x1,x2 in [(2.6,3.1),(5.15,5.65),(7.85,8.35)]:arr(x1,3.8,x2,3.8)
arr(1.52,4.45,3.95,5.05,teal,'--',-.1);arr(7.15,5.05,6.75,4.45,teal,'--');arr(10.22,5.05,10.22,4.45,gold,'--')
# acquisition row
box(.45,1.45,3.1,1.05,'Qualification ports','Herald statistics, photon number,\npath-dependent complex transfer',grey,'#f3f5f6',9.5)
box(4.05,1.45,3.1,1.05,'No-discard trial ledger','All triggers, timeout, vacuum,\nmultiple clicks, timestamps',grey,'#f3f5f6',9.5)
box(7.65,1.45,3.8,1.05,'Post-run exact-mode audit','Unseal label after acquisition;\ncompare score and expected port',grey,'#f3f5f6',9.5)
arr(1.52,3.15,1.52,2.5,grey,'--');arr(6.75,3.15,5.6,2.5,grey,'--');arr(9.9,3.15,6.8,2.5,grey,'--',-.12);arr(7.15,1.98,7.65,1.98,grey)
ax.text(.45,1.04,'Timing guard:  optical buffer group delay ≥ herald + logic + selector settle + guard.',fontsize=10,color=navy)
ax.text(.45,.65,'Solid: signal path     Dashed: control / telemetry     Gold: separate hidden-label subsystem',fontsize=9,color=grey)
ax.text(.45,.27,'PRELIMINARY DESIGN ONLY   |   No supplier pinouts, measured performance, or manufacturing approval.',fontsize=9,fontweight='bold',color=gold)
for ext in ['pdf','png','svg']:fig.savefig(R/f'source_blueprint_r07.{ext}',dpi=180,bbox_inches='tight',pad_inches=.15)
plt.close(fig)
