"""Design drawings and immutable nominal input. R35 is a NEW external-port sleeve-supported torus, not R28's distributed interior attachment."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Wedge, Rectangle, FancyArrowPatch
root=Path(__file__).resolve().parents[1]
p={'scope':'New externally accessible sleeve-supported torus, nominal ideal bond and rigid support/terminal kinematics. Not the R28 volume-foundation device.', 'Lstar_m':0.01,'mu_star_Pa':1e9,'rho_star_kg_m3':1000,'major_radius_mm':20,'body_minor_radius_mm':5,'sleeve_outer_radius_mm':5.5,'shell_outer_radius_mm':6,'body_lame_normalized':[1,1],'sleeve_lame_normalized':[0.005,0.005],'sleeve_density_normalized':1.1,'port_phi_half_deg':15,'port_psi_half_deg':30,'clearance_phi_half_deg':30,'clearance_psi_half_deg':60,'center_frequency_Hz':2345.1297,'band_relative_squared_frequency':0.001,'lead_E_Pa':2.5e9,'lead_density_kg_m3':1000,'lead_length_mm':100,'spring_E_Pa':2.5e9,'spring_density_kg_m3':1000,'spring_total_area_mm2':2,'incident_amplitude_m':1e-6,'proposed_loss_tangent_body_sleeve':1e-4,'proposed_calibration_complex_error':1e-4,'notes':'Material values are procurement targets, not verified commercial datasheets. Sleeve outer surface clamped outside windows, free clearance band, rigid axial pad in core. Rods use lambda=0 exact axial invariant model; physical pad connection/ground frame not verified.'}
(root/'results/r35_design_input.json').write_text(json.dumps(p,indent=2)+'\n')
fig,ax=plt.subplots(1,2,figsize=(11,5.6),gridspec_kw={'width_ratios':[1.15,1]})
a=ax[0]; a.set_aspect('equal');a.set_xlim(-35,35);a.set_ylim(-36,36);a.axis('off')
for R,color in [(26,'#334155'),(25.5,'#D9B56E'),(25,'#65A4BB'),(15,'white'),(14.5,'#D9B56E'),(14,'#334155')]:
    # nested annular regions: draw from outer in, then correct inner hole
    pass
for ro,ri,c in [(26,25.5,'#334155'),(25.5,25,'#D9B56E'),(25,15,'#65A4BB'),(15,14.5,'#D9B56E'),(14.5,14,'#334155')]:a.add_patch(Wedge((0,0),ro,0,360,width=ro-ri,facecolor=c,edgecolor='white',lw=.5))
for phi in [90,270]:
    # visible shell window and cap at outer side
    a.add_patch(Wedge((0,0),26,phi-30,phi+30,width=.5,facecolor='white',edgecolor='white'))
    a.add_patch(Wedge((0,0),26,phi-15,phi+15,width=.5,facecolor='#B45309',edgecolor='#78350F',lw=.6))
    y=1 if phi==90 else -1
    a.add_patch(Rectangle((-2.1,26*y if y>0 else -34),4.2,8,facecolor='#64748b',edgecolor='black',lw=.6))
    a.text(4,30*y,'Axial terminal',fontsize=8,va='center')
a.annotate('',xy=(-20,0),xytext=(0,0),arrowprops=dict(arrowstyle='<->',lw=.8));a.text(-10,2,'R = 20 mm',ha='center',fontsize=8)
a.annotate('',xy=(15,-8),xytext=(25,-8),arrowprops=dict(arrowstyle='<->',lw=.8));a.text(20,-11,'10 mm section',fontsize=7,ha='center')
a.text(0,35,'A. Monolithic torus + compliant sleeve',ha='center',weight='bold',fontsize=10)
a.text(0,-35,'Plan view; port windows symmetric',ha='center',fontsize=8)
b=ax[1];b.set_xlim(0,10);b.set_ylim(0,10);b.axis('off');b.text(5,9.75,'B. Terminal cartridge / fixture',ha='center',weight='bold',fontsize=10)
# terminal and branch
b.add_patch(Rectangle((4.1,4.2),1.8,1.2,facecolor='#B45309',edgecolor='black'));b.text(5,4.8,'Rigid\npad + mass',ha='center',va='center',color='white',fontsize=8)
b.add_patch(Rectangle((4.6,0.65),.8,3.55,facecolor='#65A4BB',edgecolor='black'));b.text(5.7,2.15,'Lead rod\n100 mm\nreplaceable area',fontsize=8,va='center');b.add_patch(Rectangle((4.1,.15),1.8,.5,facecolor='#334155'));b.text(5,.4,'matched load',ha='center',va='center',color='white',fontsize=7)
for x in [2,8]:
 b.plot([x,x,5 if x==2 else 5],[7.6,5.8,5.8],color='black',lw=1); b.plot([x,x],[7.6,8.5],color='#64748b',lw=5);b.add_patch(Rectangle((x-.8,8.5),1.6,.3,facecolor='#334155'))
b.plot([5,5],[5.4,5.8],color='black');b.text(5,7.6,'Two axial spring rods\nsliding locked clamps\n(total area 2 mm²)',ha='center',va='center',fontsize=8)
b.text(5,9.05,'Ground fixture',ha='center',fontsize=8);b.text(.15,3.2,'Pad attaches to\nsleeve window;\nclearance around pad',fontsize=8,va='center')
b.annotate('',xy=(4.05,4.5),xytext=(2.3,3.7),arrowprops=dict(arrowstyle='->',lw=.8))
fig.text(.5,.025,'R35 engineering concept | nominal dimensions | ideal bonded interfaces; not a released fabrication drawing',ha='center',fontsize=9,color='#334155');fig.tight_layout(rect=[0,.05,1,1]);fig.savefig(root/'figures/r35_blueprint.pdf',bbox_inches='tight');fig.savefig(root/'cad/R35_blueprint.png',dpi=180,bbox_inches='tight');plt.close(fig)
