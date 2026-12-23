"""Editable functional system architecture; no fabrication or facility qualification."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.backends.backend_pdf import PdfPages
P=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(10.8,7.5)); ax.set(xlim=(0,12),ylim=(0,9));ax.axis('off')
navy='#19354b'; teal='#167b82'; ochre='#9b662c'; grey='#637481'
def box(x,y,w,h,title,detail,color=navy):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.09',facecolor='white',edgecolor=color,linewidth=1.4));ax.text(x+w/2,y+h*.68,title,ha='center',va='center',fontsize=10,color=color,weight='bold');ax.text(x+w/2,y+h*.27,detail,ha='center',va='center',fontsize=8,color='#293846')
def arr(x1,y1,x2,y2,color=grey,style='-'):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=11,color=color,linewidth=1.2,linestyle=style))
ax.text(.3,8.65,'SFQED V9 | System architecture & metrology boundary',fontsize=17,weight='bold',color=navy)
ax.text(.3,8.23,'Functional engineering concept • facility and component ratings not qualified',fontsize=9,color=grey)
ax.add_patch(FancyBboxPatch((.25,.7),11.5,7.2,boxstyle='round,pad=.06',fill=False,edgecolor=grey,linestyle='--'))
box(4.3,6.85,3.4,.7,'S0  Supply + metering','W+, W−, stored-energy reset')
box(.65,5.35,3.0,.9,'S1  Pulse A','field waveform + incoming flux',teal)
box(8.35,5.35,3,.9,'S2  Pulse B','field waveform + incoming flux',teal)
box(4.4,4.7,3.2,1.15,'S3  Vacuum interaction','F, G; in/out spectral definition\nindependent photon background',ochre)
box(.65,3.25,3,.85,'S4  Field diagnostics','outgoing flux + polarization',teal)
box(8.35,3.25,3,.85,'S5  Background diagnostics','photons + material backgrounds',teal)
box(4.4,2.95,3.2,.8,'S6  Charge transport','acceptance + matched collection',ochre)
box(2.0,1.55,3,.85,'S7  Electron channel','charge, spectrum, live time')
box(7.0,1.55,3,.85,'S8  Positron channel','charge, spectrum, live time')
box(4.25,.85,3.5,.46,'S9  Coincidence / ledger','')
arr(5,6.85,2.15,6.25);arr(7,6.85,9.85,6.25);arr(3.65,5.8,4.4,5.35,teal);arr(8.35,5.8,7.6,5.35,teal)
arr(4.4,5,3.65,3.8);arr(7.6,5,8.35,3.8);arr(6,4.7,6,3.75);arr(5.2,2.95,3.5,2.4);arr(6.8,2.95,8.5,2.4);arr(3.5,1.55,5.1,1.31);arr(8.5,1.55,6.9,1.31)
ax.text(.45,.43,'Independent facility protection, access interlocks, radiation and vacuum qualification are mandatory before energization.',fontsize=8,color=grey)
fig.savefig(P/'v9_blueprint.pdf',bbox_inches='tight');fig.savefig(P/'v9_blueprint.png',dpi=180,bbox_inches='tight');plt.close(fig)
