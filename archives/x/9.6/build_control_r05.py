"""Generate instrument-level wiring blueprint (not a PCB or a driver)."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
root=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(12,7.2));ax.set_xlim(0,12);ax.set_ylim(0,7.3);ax.axis('off')
def block(x,y,w,h,t,body='',c='#edf3f8'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.04,rounding_size=.08',fc=c,ec='#32485d',lw=1.2));ax.text(x+w/2,y+h*.68,t,ha='center',va='center',fontsize=9.5,weight='bold',color='#182e40');ax.text(x+w/2,y+h*.27,body,ha='center',va='center',fontsize=8,color='#34495e')
def arrow(a,b,label='',off=(0,0),color='#466174'):
    ax.annotate('',b,a,arrowprops=dict(arrowstyle='-|>',lw=1.3,color=color));
    if label: ax.text((a[0]+b[0])/2+off[0],(a[1]+b[1])/2+off[1],label,fontsize=7.8,ha='center',va='center',color=color,bbox=dict(fc='white',ec='none',pad=.8))
block(.3,5.8,2.7,.9,'Safety interlock','E-stop / cover / watchdog','#f8e6e2')
block(4.5,5.8,3,.9,'Master sequencer','fixed cycle + clock')
block(9.0,5.8,2.7,.9,'Private oracle controller','uniform pair RNG / commit','#f9eee0')
block(.3,3.9,2.7,1.0,'Event-ready source','herald + delay + shutter','#e8f4ed')
block(4.5,3.9,3,1.0,'Shared A / B optical bench','6 motorized gate axes')
block(9.0,3.9,2.7,1.0,'Motor drives A and B','fixed settle window','#f9eee0')
block(.3,1.9,2.7,1.0,'PZT lock controller','label-blind pilot; hold')
block(4.5,1.9,3,1.0,'4-channel SNSPD readout','D++, D+−, D−+, D−−')
block(9.0,1.9,2.7,1.0,'Time tagger / decoder','clock + herald + clicks')
block(4.5,.2,3,.85,'Append-only trial ledger','vacuum / multi / faults retained','#e8f4ed')
arrow((3,6.25),(4.5,6.25),'SAFE / inhibit',off=(0,.17),color='#a23e35')
arrow((1.65,5.8),(1.65,4.9),'hard shutter enable',off=(1.0,0),color='#a23e35')
arrow((7.5,6.25),(9,6.25),'cycle ID',off=(0,.16));arrow((10.35,5.8),(10.35,4.9),'angles only',off=(.64,0))
arrow((9,4.4),(7.5,4.4),'axis cables',off=(0,.16));arrow((4.5,5.95),(3,4.75),'fixed trigger',off=(-.05,.15));arrow((6,5.8),(6,4.9),'enable / hold',off=(.8,0))
arrow((3,4.4),(4.5,4.4),'1550 nm signal',off=(0,.16),color='#137c71')
arrow((3,2.4),(4.5,4.02),'PZT drive',off=(-.25,-.2));arrow((6,3.9),(6,2.9),'4 optical fibres',off=(.75,0),color='#137c71')
arrow((7.5,2.4),(9,2.4),'4 digital events',off=(0,.18));arrow((7.5,5.95),(9,2.83),'clock / cycle sync',off=(.04,.32))
# Herald routed on separate timing cable, drawn below left source and above PZT.
ax.plot([1.65,1.65,8.2],[3.9,3.45,3.45],color='#466174',lw=1.3);arrow((8.2,3.45),(9.3,2.9),'herald marker',off=(-.22,-.17))
arrow((10.35,1.9),(7.5,.62),'blind decisions',off=(0,.13));ax.text(9.1,.4,'Reveal labels only after ledger seal.\nNo label cable to decoder.',fontsize=8.5,ha='left',color='#a14b25')
fig.suptitle('ICO R05  /  instrument interconnect and control separation',x=.075,ha='left',fontsize=17,weight='bold');fig.text(.075,.026,'Signal directions are logical. Use vendor-rated isolated interfaces; verify levels, termination and fail-safe operation before energizing. Not a released PCB design.',fontsize=8.5,color='#475569');fig.tight_layout(rect=[.01,.05,.99,.93]);
for ext in ['pdf','svg','png']:fig.savefig(root/f'control_blueprint_r05.{ext}',dpi=150,bbox_inches='tight')
plt.close(fig)
