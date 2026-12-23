import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch, FancyBboxPatch
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans'})
fig=plt.figure(figsize=(11.7,8.3),facecolor='white'); fig.suptitle('R07 | Gated capture, storage and release QPIC cell',fontsize=20,fontweight='bold',y=.96)
fig.text(.05,.905,'Conceptual engineering blueprint  •  dimensions are design inputs, not process qualification',fontsize=11,color='#43576b')
ax=fig.add_axes([.05,.40,.52,.46]); ax.set_aspect('equal');ax.set_xlim(-3.3,3.3);ax.set_ylim(-2.5,2.3);ax.set_title('A   Photonic top view (generic reference, µm)',loc='left',fontweight='bold')
ax.add_patch(Rectangle((-2.8,-1.59),5.6,.34,color='#387b9a',alpha=.85));ax.add_patch(Circle((0,0),1.15,color='#387b9a'));ax.add_patch(Circle((0,0),.85,color='white')); ax.scatter([0],[1.0],s=95,c='#c25b33',zorder=5);ax.annotate('Emitter / dipole',(0,1),(.9,1.85),arrowprops={'arrowstyle':'->'},fontsize=10);ax.annotate('Ring width 0.30',(1.0,.1),(1.55,.65),arrowprops={'arrowstyle':'->'});ax.annotate('Gap 0.10',(0,-1.2),(.65,-.78),arrowprops={'arrowstyle':'->'});ax.annotate('Bus width 0.34',(-1.8,-1.42),(-2.5,-2.08),arrowprops={'arrowstyle':'->'});ax.annotate('Output', (2.8,-1.42),(1.8,-2.12),arrowprops={'arrowstyle':'->'}); ax.set_xlabel('x (µm)');ax.set_ylabel('y (µm)');ax.grid(alpha=.12)
ax2=fig.add_axes([.60,.43,.35,.40]);ax2.set_xlim(0,10);ax2.set_ylim(0,8);ax2.axis('off');ax2.set_title('B   Vertical and electrical interface',loc='left',fontweight='bold')
for y,h,c,s in [(0.6,1.0,'#b7c3cf','Substrate / thermal path'),(1.6,1.5,'#dfe7ed','Low-index cladding'),(3.1,.8,'#387b9a','Core / coupling plane'),(3.9,.7,'#e9edf2','Bonding / spacer'),(4.6,.45,'#c25b33','Emitter membrane'),(5.05,.6,'#f5e6c4','Gate dielectric')]:
 ax2.add_patch(Rectangle((.6,y),8.8,h,color=c));ax2.text(5,y+h/2,s,ha='center',va='center',fontsize=9,color='white' if c=='#387b9a' else '#1b2836')
for x in [1.1,6.8]:ax2.add_patch(Rectangle((x,5.65),2.1,.5,color='#6d737e'))
ax2.text(5,6.55,'Charge / Stark gates, isolated contacts',ha='center',fontsize=9);ax2.text(5,.05,'Layer thickness, metal loss and heat interface: TBD',ha='center',fontsize=9)
ax3=fig.add_axes([.05,.095,.90,.23]);ax3.set_xlim(0,16);ax3.set_ylim(0,4);ax3.axis('off');ax3.set_title('C   Controlled single-photon circuit and sequence',loc='left',fontweight='bold')
labels=['Capture / herald\nprepare emitter','Coherent swap\ng(t), Δ(t)','Storage mode\nκe ≈ 0','Release gate\nκe(t)','Mode match /\nroute / detect']; xs=[.05,3.25,6.45,9.65,12.85]
for x,s in zip(xs,labels):
 ax3.add_patch(FancyBboxPatch((x,1.2),2.95,1.75,boxstyle='round,pad=.03',edgecolor='#387b9a',facecolor='#eaf2f7'));ax3.text(x+1.475,2.075,s,ha='center',va='center',fontsize=10)
for x in xs[:-1]:ax3.add_patch(FancyArrowPatch((x+2.96,2.075),(x+3.24,2.075),arrowstyle='-|>',mutation_scale=12,color='#283e52'))
ax3.text(.1,.48,'Common clock: capture window → store → fixed release time.  Failures flagged; no uncounted postselection.',fontsize=10,color='#43576b')
fig.savefig('blueprint_r07.pdf',bbox_inches='tight');fig.savefig('blueprint_r07.png',dpi=150,bbox_inches='tight')
