#!/usr/bin/env python3
"""Create paper figures and two A4 blueprint pages from r12_results.json."""
from pathlib import Path
import json, math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Arc
from matplotlib.lines import Line2D
import numpy as np
import r12_verify as rv

ROOT=Path(__file__).resolve().parent
FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)
results=json.loads((ROOT/'r12_results.json').read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                     'pdf.fonttype':42,'axes.titlesize':11,'axes.labelsize':10})
navy='#182b40';dark='#283949';teal='#237e8c';orange='#b96528';grey='#6c7c89';light='#e9eff3';green='#3b765d'

# A reproducible iterative-residual chart (not a claim of certified interval arithmetic).
def iterative_trace(twist):
    bonds=rv.make_bonds(twist)
    x=np.r_[rv.v_gate,np.linalg.solve(rv.Lem,rv.LM_rhs),rv.source_eta]
    out=[]
    for k in range(11):
        y,_=rv.fixed_point(x,bonds)
        out.append(max(np.linalg.norm(y-x),1e-17))
        x=y
    return out

fig,ax=plt.subplots(figsize=(7.0,3.5))
for twist,lab,sty,col in [(False,'Ordinary closure','o-',teal),(True,'Exchange closure','s--',orange)]:
    vals=iterative_trace(twist)
    ax.semilogy(range(len(vals)),vals,sty,linewidth=1.9,markersize=4,label=lab,color=col)
ax.set_xlabel('Simultaneous fixed-point iteration')
ax.set_ylabel('Euclidean update norm')
ax.set_ylim(1e-17,1e0); ax.set_xlim(0,10)
ax.grid(True,which='both',alpha=.25)
ax.legend(frameon=False,loc='upper right')
fig.tight_layout();fig.savefig(FIG/'r12_joint_convergence.pdf',bbox_inches='tight');plt.close(fig)

fig,axs=plt.subplots(1,2,figsize=(7.0,2.85))
labels=['Ordinary','Exchange']
for ax,key,title,unit,col in [(axs[0],'gap','Minimum |BdG energy|','Energy units',teal),
                               (axs[1],'GLL','Left-contact G(0)','e²/h',orange)]:
    vals=[results['ordinary'][key],results['exchange'][key]]
    bars=ax.bar(labels,vals,color=[col,grey],width=.59)
    for bar,v in zip(bars,vals):
        ax.text(bar.get_x()+bar.get_width()/2,v*1.04,f'{v:.6f}',ha='center',va='bottom',fontsize=9)
    ax.set_title(title,fontweight='medium')
    ax.set_ylabel(unit);ax.set_ylim(0,max(vals)*1.33)
    ax.spines[['top','right']].set_visible(False)
fig.tight_layout(w_pad=3);fig.savefig(FIG/'r12_closure_comparison.pdf',bbox_inches='tight');plt.close(fig)

# Each page is A4 portrait; no overlapping floating labels.
page_w,page_h=8.27,11.69
with PdfPages(ROOT/'device_r12_joint_fields.pdf') as pdf:
    fig=plt.figure(figsize=(page_w,page_h))
    ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off')
    ax.text(.065,.960,'R12  |  Joint Poisson–London–parent-BCS–BdG device model',
            fontsize=15,color=navy,fontweight='bold',va='top')
    ax.text(.065,.929,'Computational architecture • 2×2×2 common mesh • synthetic inputs',
            fontsize=10,color=grey,va='top')
    ax.plot([.065,.935],[.910,.910],color=light,linewidth=1.5)
    ax.text(.065,.887,'A   Two wire-loop closures and three independent Josephson controls',
            fontsize=11,fontweight='bold',color=navy,va='top')
    # Square loops with tilted z projection.
    sq=np.array([[.13,.790],[.29,.790],[.29,.850],[.13,.850]])
    offs=np.array([.27,-.030])
    for z,off in [(0,np.zeros(2)),(1,offs)]:
        coords=sq+off
        for k in range(3):ax.plot(coords[k:k+2,0],coords[k:k+2,1],color=teal,linewidth=2.6)
        for k,(x,y) in enumerate(coords):
            ax.scatter([x],[y],s=160,facecolor='white',edgecolor=navy,zorder=4)
            if z==0:
                ax.text(x,y+.019,['0','θ1','θ2','θ3'][k],fontsize=8,ha='center',color=navy)
        ax.text(coords[0,0]-.055,coords[0,1]-0.013,f'z={z}',color=grey,fontsize=9)
    ax.plot([sq[3,0],sq[0,0]],[sq[3,1],sq[0,1]],color=grey,linestyle=':',linewidth=1.6)
    ax.plot([sq[3,0]+offs[0],sq[0,0]+offs[0]],[sq[3,1]+offs[1],sq[0,1]+offs[1]],color=grey,linestyle=':',linewidth=1.6)
    ax.plot([sq[3,0],sq[0,0]+offs[0]],[sq[3,1],sq[0,1]+offs[1]],color=orange,linestyle='--',linewidth=2)
    ax.plot([sq[3,0]+offs[0],sq[0,0]],[sq[3,1]+offs[1],sq[0,1]],color=orange,linestyle='--',linewidth=2)
    ax.text(.70,.815,'Ordinary closure',fontsize=9,color=grey)
    ax.plot([.64,.685],[.820,.820],linestyle=':',color=grey)
    ax.text(.70,.786,'Z₂ exchange seam',fontsize=9,color=orange)
    ax.plot([.64,.685],[.792,.792],linestyle='--',color=orange)
    ax.text(.66,.756,'Four islands; three phase biases\nTwo wire contacts; one reference',
            fontsize=8.1,va='top',color=dark,linespacing=1.25)
    ax.plot([.065,.935],[.710,.710],color=light,linewidth=1.2)
    ax.text(.065,.686,'B   Self-consistent fields (all on the same sites and links)',
            fontsize=11,fontweight='bold',color=navy)
    boxes=[(.065,.57,.26,.074,'3D Poisson','K = e² A⁻¹'),
           (.365,.57,.27,.074,'Maxwell–London','L = CᵀC + λ I'),
           (.675,.57,.26,.074,'Parent BCS','d = η − g Fd / 2')]
    for xx,yy,ww,hh,tt,ss in boxes:
        patch=FancyBboxPatch((xx,yy),ww,hh,boxstyle='round,pad=0.012',
            facecolor=light,edgecolor='#c2cfd9',linewidth=1)
        ax.add_patch(patch)
        ax.text(xx+ww/2,yy+.049,tt,fontsize=9.5,ha='center',fontweight='bold',color=navy)
        ax.text(xx+ww/2,yy+.016,ss,fontsize=9,ha='center',color=dark)
    patch=FancyBboxPatch((.29,.423),.42,.079,boxstyle='round,pad=0.012',
        facecolor='#e2f0ee',edgecolor='#a7c7c1')
    ax.add_patch(patch)
    ax.text(.5,.474,'64 × 64 spinful parent + wire BdG',fontsize=11,ha='center',fontweight='bold',color=navy)
    ax.text(.5,.442,'Energies • density • current • anomalous amplitudes',
            fontsize=9,ha='center',color=dark)
    for xx in [.195,.5,.805]:
        ax.annotate('',xy=(xx,.515),xytext=(xx,.565),arrowprops={'arrowstyle':'->','lw':1.7,'color':teal})
        ax.annotate('',xy=(xx,.557),xytext=(xx,.512),arrowprops={'arrowstyle':'->','lw':.9,'color':orange,'linestyle':'--'})
    ax.text(.065,.382,'C   Exact mathematical interface',fontsize=11,fontweight='bold',color=navy)
    ax.text(.08,.350,'Finite-dimensional existence: Brouwer fixed-point theorem',fontsize=9.5,color=dark)
    ax.text(.08,.319,'Global uniqueness: q = ||J|| [β L1² / 8 + √D L2 / 4] < 1',fontsize=9.5,color=dark)
    ax.text(.08,.288,'Gauge covariance: a → a + Gχ,  θ → θ + χ,  C G = 0',fontsize=9.5,color=dark)
    ax.text(.08,.257,'Gaussian disorder: fixed-point sensitivity + Weyl gap bound',fontsize=9.5,color=dark)
    ax.plot([.065,.935],[.226,.226],color=light,linewidth=1.2)
    ax.text(.065,.202,'Physics boundary',fontsize=10.3,fontweight='bold',color=navy)
    ax.text(.065,.178,
            'An imposed parent pairing source η stabilizes the globally unique numerical solution.\n'
            'Source-free spontaneous BCS pairing is analyzed separately.  No real material\n'
            'constants, continuum solid-torus mesh, braiding, or measured Majorana claim.',
            fontsize=9,color=dark,linespacing=1.45,va='top')
    ax.text(.065,.050,'Figure R12-D1. Device graph and solver connectivity; not a fabrication-certified drawing.',
            fontsize=8.3,color=grey)
    pdf.savefig(fig);plt.close(fig)

    fig=plt.figure(figsize=(page_w,page_h))
    fig.text(.07,.957,'R12  |  Numerical certificate and measurement limits',
             fontsize=15,fontweight='bold',color=navy,va='top')
    fig.text(.07,.926,'Theorem-controlled convergence • finite BdG results • Gaussian tolerance',
             fontsize=10,color=grey,va='top')
    ax1=fig.add_axes([.13,.628,.78,.237])
    for twist,lab,style,color in [(False,'Ordinary','o-',teal),(True,'Exchange','s--',orange)]:
        vals=iterative_trace(twist)
        ax1.semilogy(range(len(vals)),vals,style,linewidth=1.8,markersize=3.8,
                     label=lab,color=color)
    ax1.set_ylim(1e-17,1e0);ax1.set_xlim(0,10)
    ax1.set_ylabel('Update norm')
    ax1.set_xlabel('Joint fixed-point iteration')
    ax1.grid(True,alpha=.25,which='major');ax1.legend(loc='upper right',frameon=False,fontsize=9)
    fig.text(.07,.576,'Figure R12-D2. Global convergence with q < 0.60 (synthetic fixed-source branch).',
             fontsize=8.5,color=grey)
    ax2=fig.add_axes([.13,.362,.34,.185]);ax3=fig.add_axes([.58,.362,.34,.185])
    for ax,key,title,unit,col in [(ax2,'gap','Minimum BdG |E|','energy units',teal),
                                   (ax3,'GLL','Two-terminal GLL(0)','e²/h',orange)]:
        data=[results['ordinary'][key],results['exchange'][key]]
        bars=ax.bar(['Ord.','Z₂ seam'],data,color=[col,grey],width=.57)
        for b,v in zip(bars,data):
            ax.text(b.get_x()+b.get_width()/2,1.045*v,f'{v:.5f}',ha='center',fontsize=8)
        ax.set_title(title,fontsize=9.5,fontweight='medium');ax.set_ylabel(unit,fontsize=9)
        ax.set_ylim(0,max(data)*1.36);ax.spines[['top','right']].set_visible(False)
    fig.text(.07,.324,'Figure R12-D3. Contact spectra depend on closure; neither column identifies Majorana by itself.',
             fontsize=8.5,color=grey)
    fig.text(.07,.281,'Analytic tolerance ledger',fontsize=10.8,fontweight='bold',color=navy)
    fig.text(.084,.251,'Gaussian σ = 0.0002   |   max |δμ| ≤ 0.001   |   P ≥ 99.994037%',fontsize=9.3,color=dark)
    fig.text(.084,.224,'Certified field-response formula: ||δx|| ≤ [β ||J|| L1 / 4(1−q)] ||δμ||',fontsize=9.2,color=dark)
    fig.text(.084,.197,'Conditional gap margins using numerical base eigenvalues:',fontsize=9.2,color=dark)
    fig.text(.11,.170,'Ordinary  ≥ 0.058383      |      Z₂ exchange  ≥ 0.006447',fontsize=9.5,color=teal,fontweight='bold')
    fig.text(.07,.124,'Important: these margins are not interval-certified spectral enclosures.',
             fontsize=9,color=orange,fontweight='bold')
    fig.text(.07,.099,'The source-free parent BCS solver also finds a nonzero numerical stationary branch;',
             fontsize=8.9,color=dark)
    fig.text(.07,.078,'the theorem separately proves that the unique source-assisted branch is not spontaneous.',
             fontsize=8.9,color=dark)
    fig.text(.07,.043,'Figure R12-D4. Synthetic finite model, no experimental or material calibration.',
             fontsize=8.3,color=grey)
    pdf.savefig(fig);plt.close(fig)
print('Generated R12 figures and 2-page blueprint')
