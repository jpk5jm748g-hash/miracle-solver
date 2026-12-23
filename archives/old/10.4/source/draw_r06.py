#!/usr/bin/env python3
"""Draw actual R06 Clifford gadget and fault certificate (not lab photos)."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle,FancyBboxPatch
from certify_r06 import make_check
ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'figures'
OUT.mkdir(exist_ok=True)

def save(fig,name):
    fig.savefig(OUT/(name+'.pdf'),bbox_inches='tight')
    fig.savefig(OUT/(name+'.png'),dpi=205,bbox_inches='tight')
    plt.close(fig)

def circuit():
    gates,_=make_check(0,True)
    labels=['s : |+> (X read)','f0 : |0> (Z read)','f1 : |0> (Z read)']+[f'd{i+1}' for i in range(5)]
    yp={5:7,6:6,7:5,0:4,1:3,2:2,3:1,4:0}
    fig,ax=plt.subplots(figsize=(15.0,6.6))
    for q,y in yp.items():
        ax.plot([0.5,len(gates)+1.35],[y,y],lw=1.15,c='0.40')
        ax.text(.26,y,labels[[5,6,7,0,1,2,3,4].index(q)],ha='right',va='center',fontsize=9.4)
    phase=['f0 open','P1=X','f1 open','P2=Z','f0 close','P3=Z','f1 close','P4=X']
    for i,g in enumerate(gates):
        typ,c,t=g;x=i+1.1
        if typ=='H':
            yy=yp[c]
            ax.add_patch(Rectangle((x-.26,yy-.22),.52,.44,facecolor='white',edgecolor='0.15',lw=1.15,zorder=3))
            ax.text(x,yy,'H',ha='center',va='center',fontsize=9.6,zorder=4)
        else:
            y1,y2=yp[c],yp[t]
            ax.plot([x,x],[y1,y2],c='0.10',lw=1.15,zorder=2)
            ax.add_patch(Circle((x,y1),.09,fc='0.10',ec='0.10',zorder=3))
            ax.add_patch(Circle((x,y2),.235,fc='white',ec='0.10',lw=1.2,zorder=3))
            ax.plot([x-.17,x+.17],[y2,y2],c='0.10',lw=1.05,zorder=4)
            ax.plot([x,x],[y2-.17,y2+.17],c='0.10',lw=1.05,zorder=4)
        if g[0]=='CX' and g[2] in (6,7):
            # flag gates in order
            msg=['f0 on','f1 on','f0 off','f1 off'][sum(1 for x in gates[:i+1] if x[0]=='CX' and x[2] in (6,7))-1]
            ax.text(x,7.38,msg,ha='center',va='bottom',fontsize=7.7,rotation=40)
    xx=len(gates)+1.75
    for q,label in ((5,'X read'),(6,'Z flag'),(7,'Z flag')):
        y=yp[q]
        ax.add_patch(FancyBboxPatch((xx-.39,y-.22),.78,.44,boxstyle='round,pad=0.02',fc='.92',ec='.20'))
        ax.text(xx,y,label,ha='center',va='center',fontsize=8)
    ax.set_xlim(-1.0,len(gates)+2.6);ax.set_ylim(-.65,8.15)
    ax.set_axis_off()
    ax.set_title('R06 concrete [[5,1,3]] two-flag extraction gadget for S1 = XZZXI',fontsize=13,loc='left',pad=18)
    ax.text(.5,-.55,'All CZ interactions expanded exactly as H(data) - CX(s,data) - H(data).  Five data ions plus three temporary ancilla ions.',fontsize=9)
    save(fig,'r06_gate_level_check')

def events():
    s=json.loads((ROOT/'data'/'results_r06.json').read_text())
    fig,axs=plt.subplots(1,2,figsize=(12,4.5))
    axi=axs[0]
    vals=[s['one_flag_comparison']['ambiguous_observation_keys'],s['non_equivalent_error_ambiguities']]
    bars=axi.bar(['1-flag\nwhole-check','2 flags\noverlapping'],vals,linewidth=1,edgecolor='black',alpha=.75)
    for b,v in zip(bars,vals):axi.text(b.get_x()+b.get_width()/2,v+.25,str(v),ha='center',weight='bold',fontsize=13)
    axi.set_ylim(0,10)
    axi.set_ylabel('Incompatible error-coset keys')
    axi.set_title('Exact decoder ambiguity (single fault)')
    ax=axs[1]
    vals=[c[2] for c in s['detector_cones_current_previous_total']]
    bars=ax.bar(['check 1','check 2','check 3','check 4'],vals,linewidth=1,edgecolor='black',alpha=.75)
    for b,v in zip(bars,vals):ax.text(b.get_x()+b.get_width()/2,v+.7,str(v),ha='center',fontsize=10)
    ax.axhline(s['g_max_event_bit_witness_cone'],ls=':',c='0.2',lw=1)
    ax.set_ylim(0,78)
    ax.set_ylabel('Distinct faulty locations in 2-round witness cone')
    ax.set_title('Actual event-bit geometry, not an assumed toric graph')
    fig.suptitle('R06 exact Pauli propagation: 92 locations, 660 one-fault cases',fontsize=13)
    fig.tight_layout();save(fig,'r06_fault_audit')

def architecture():
    fig,ax=plt.subplots(figsize=(15,5.5));ax.set_xlim(0,16);ax.set_ylim(0,6);ax.axis('off')
    blocks=[(0.3,3.5,2.8,1.55,'Gaussian pilot\nWiener posterior','512 phases,\nnoise covariance'),
            (3.4,3.5,2.8,1.55,'T³ control\n3 independent actuators','θ1, θ2, θ3'),
            (6.5,3.5,2.8,1.55,'Solid-torus PIC\n3 SiN rings','heralded\nphoton mode'),
            (9.6,3.5,2.8,1.55,'Möbius swap-echo\ndual-rail D S D','survival amplitude\nab, not gain'),
            (12.7,3.5,3.0,1.55,'Ion–photon interface\ntelecom QFC required','NOT verified')]
    for (x,y,w,h,label,small) in blocks:
        patch=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.11',fc='#edf3f8',ec='#42556a',lw=1.25)
        ax.add_patch(patch)
        ax.text(x+w/2,y+h*.64,label,va='center',ha='center',fontsize=11,weight='bold')
        ax.text(x+w/2,y+h*.18,small,va='center',ha='center',fontsize=9)
    for i in range(len(blocks)-1):
        end=blocks[i][0]+blocks[i][2];start=blocks[i+1][0]
        ax.annotate('',xy=(start-.1,4.25),xytext=(end+.08,4.25),arrowprops=dict(arrowstyle='->',lw=1.5,color='#3e5267'))
    ax.plot([14.2,14.2],[3.5,2.85],c='#3e5267',lw=1.4)
    ax.annotate('',xy=(11.55,2.85),xytext=(14.2,2.85),arrowprops=dict(arrowstyle='->',lw=1.5))
    box=FancyBboxPatch((7.3,.53),8.4,1.55,boxstyle='round,pad=.12',fc='#f7f1e6',ec='#8a623b',lw=1.4)
    ax.add_patch(box)
    ax.text(11.5,1.58,'Trapped-ion [[5,1,3]] memory: 4 stabilizers x (8 CX + 4 H)',fontsize=12,weight='bold',ha='center')
    ax.text(11.5,1.05,'2 overlapping flag ancillas + 1 syndrome ancilla; event cones g=65, w=7',ha='center',fontsize=10)
    ax.text(11.5,.67,'Ideal final syndrome required for single-fault decoding; no measured error-rate certificate',ha='center',fontsize=9)
    ax.text(.4,1.7,'Heralding → storage → conditional\nflagged recovery → encoded Bell swapping',fontsize=12,va='center')
    ax.set_title('R06 integrated four-tool quantum repeater: candidate hardware, not fabricated',fontsize=14,loc='left')
    fig.tight_layout();save(fig,'r06_four_tool_physical_stack')


def native_compiler():
    fig,ax=plt.subplots(figsize=(11.8,2.8))
    ax.set_xlim(0,11);ax.set_ylim(-.4,2.4)
    ax.set_axis_off()
    for y,label in ((1.7,'c  (control)'),(.4,'t  (target)')):
        ax.plot([1.3,10.5],[y,y],color='0.35',linewidth=1.3)
        ax.text(1.1,y,label,ha='right',va='center',fontsize=11)
    gates=[('Hc',2.0),('XX+',3.1),('Hc',4.2),('Ht',5.25),('Sc',6.3),('St',7.35),('Ht',8.4)]
    for label,xx in gates:
        if label=='XX+':
            ax.add_patch(FancyBboxPatch((xx-.45,.24),.9,1.65,boxstyle='round,pad=.03',fc='#f4e8d7',ec='0.2',lw=1.4))
            ax.text(xx,1.10,'XX+',ha='center',va='center',fontsize=11,weight='bold')
        else:
            yy=1.7 if label[-1]=='c' else .4
            ax.add_patch(Rectangle((xx-.3,yy-.23),.60,.46,facecolor='white',edgecolor='0.15',lw=1.2,zorder=3))
            ax.text(xx,yy,label[0],ha='center',va='center',fontsize=11,zorder=4)
    ax.text(9.1,1.75,'= CX',fontsize=11,weight='bold')
    ax.text(9.1,1.25,'(global phase ignored)',fontsize=9)
    ax.set_title('Native trapped-ion Clifford decomposition: 1 XX entangler + 6 local rotations',loc='left',fontsize=13,pad=13)
    ax.text(1.35,-.2,'S = Rz(pi/2); XX+ = exp(+i pi Xc Xt / 4).   All seven pulses are explicit fault locations.',fontsize=10)
    fig.tight_layout();save(fig,'r06_native_cnot')

if __name__=='__main__':
    circuit();events();architecture();native_compiler()
