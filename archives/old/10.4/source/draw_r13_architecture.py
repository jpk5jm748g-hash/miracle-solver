from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
root=Path(__file__).resolve().parents[1]
f=root/'figures'
fig,ax=plt.subplots(figsize=(12,4.3));ax.set_xlim(0,12);ax.set_ylim(0,4.3);ax.axis('off')
boxes=[(.1,2.25,1.7,1.0,'Gaussian\nshaped photon'),
(2.05,2.25,1.65,1,'Apply $P$\n$T^3: Z$\nMöbius: $X$'),
(4.0,2.25,1.75,1,'Solid-torus\nthree-ring circuit'),
(6.05,2.25,1.65,1,'Physical CPTP\nnoise $\\mathcal{E}$'),
(8.0,2.25,1.65,1,'Undo $P$\nPauli-frame'),
(9.95,2.25,1.9,1,'Ion-memory\nBell/Choi test')]
for x,y,w,h,lab in boxes:
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.12',facecolor='#F1F5FA',edgecolor='#354962',linewidth=1.3))
    ax.text(x+w/2,y+h/2,lab,va='center',ha='center',fontsize=9.8)
for (x1,y,w,h,_),(x2,*_) in zip(boxes[:-1],boxes[1:]):
    ax.add_patch(FancyArrowPatch((x1+w+.06,y+.5),(x2-.1,y+.5),arrowstyle='-|>',mutation_scale=14,linewidth=1.5,color='#304766'))
ax.add_patch(FancyBboxPatch((2.35,.55),6.6,.6,boxstyle='round,pad=.12',facecolor='#F4F9F3',edgecolor='#3F6646',linewidth=1.2))
ax.text(5.65,.85,'FPGA: fresh random Pauli frame $P\\in\\{I,X,Y,Z\\}$; retain calibration seed',ha='center',va='center',fontsize=10)
for xpos in (2.8,8.55):
    ax.add_patch(FancyArrowPatch((xpos,1.28),(xpos,2.13),arrowstyle='-|>',mutation_scale=13,linewidth=1.1,color='#3F6646'))
ax.text(.08,3.9,'R13: Four-tool optical noise tailoring and diamond-norm calibration',fontsize=15,weight='bold',color='#253957')
ax.text(.08,.09,'Mathematical circuit architecture. No fabricated components or measured 100% optical efficiency claimed.',fontsize=9,color='#505965')
fig.tight_layout();fig.savefig(f/'r13_frame_circuit.pdf');fig.savefig(f/'r13_frame_circuit.png',dpi=170)
