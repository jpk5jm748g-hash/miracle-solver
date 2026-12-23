from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
from matplotlib.backends.backend_pdf import PdfPages
P=Path(__file__).resolve().parents[1]; g=json.loads((P/'data/design_v11.json').read_text())['geometry_um']; R=g['ring_radius']; w=g['ring_width']; gap=g['ring_gap_trial']; cx=(2*R+w+gap)/2
with PdfPages(P/'figures/device_blueprint_v11.pdf') as pdf:
 fig,ax=plt.subplots(figsize=(8.27,11.69)); ax.set_aspect('equal');ax.set_xlim(-120,120);ax.set_ylim(-100,100);ax.set_xlabel('x (um)');ax.set_ylabel('y (um)');ax.set_title('QMOT V11 / R1: paired wide rings\nTop layout, dimensions in micrometres — NOT MASK RELEASE',fontsize=12)
 for x,tag in [(-cx,'P'),(cx,'S')]:
  for radius,color,ls in [(R+w/2,'#154c79','-'),(R-w/2,'#154c79','-'),(R-4,'#b97020','--'),(R-7,'#b97020','--')]:ax.add_patch(Circle((x,0),radius,fill=False,color=color,ls=ls,lw=1.6))
  ax.text(x,0,tag,ha='center',va='center',fontsize=13);ax.plot([x,x],[0,R],color='k',lw=.7);ax.text(x+2,21,'R=50',rotation=90,fontsize=9)
 ax.add_patch(Rectangle((-115,R+w/2+g['bus_gap_trial']),230,g['bus_width_trial'],facecolor='#154c79',alpha=.45));ax.text(0,57,'Optical bus (trial)',ha='center')
 ax.annotate('1.2 gap (trial)',xy=(0,0),xytext=(0,-72),arrowprops=dict(arrowstyle='->'),ha='center');ax.text(0,-89,'Orange dashed: inner thermal via annulus, 2.25 um clearance to LN edge.\nRF electrodes above/below rings; port and routing are not DRC qualified.',ha='center',fontsize=9)
 pdf.savefig(fig);plt.close(fig)
 fig,ax=plt.subplots(figsize=(8.27,11.69));ax.set_aspect('equal');ax.set_xlim(-8,5);ax.set_ylim(-3.2,3.8);ax.set_xlabel('Radial offset (um)');ax.set_ylabel('z (um)');ax.set_title('Cross-section and thermal path (one ring)\nAxisymmetric screening model; no full vector or fabrication sign-off',fontsize=12)
 ax.add_patch(Rectangle((-8,-.9),13,1.8,fc='#dcebf1',ec='black',lw=.5));ax.add_patch(Rectangle((-8,-2.3),13,1.4,fc='#a3a7aa',ec='black',lw=.5));ax.add_patch(Rectangle((-w/2,-.3),w,.6,fc='#154c79'));ax.text(0,0,'LiNbO3',ha='center',color='white',fontsize=9)
 for y in [.9,-1.0]:ax.add_patch(Rectangle((-1.85,y),3.7,.1,fc='#555555'));ax.text(2.05,y+.04,'RF metal',fontsize=8)
 ax.add_patch(Rectangle((-7,-.9),3,.6,fc='#b97020',alpha=.8));ax.text(-5.5,-.6,'thermal via',ha='center',fontsize=8);ax.annotate('heat to sink',xy=(-5.5,-1.5),xytext=(-3.2,.7),arrowprops=dict(arrowstyle='->',color='#b97020'),fontsize=9);ax.text(0,-1.8,'cold substrate / interface',ha='center');ax.text(-.2,2.6,'Top/bottom oxide 0.6 um; LN 0.6 um.\nVia conductivity and contact are swept, not measured.\nElectrode stack / actual substrate leakage remain open.',ha='center',fontsize=9)
 pdf.savefig(fig);plt.close(fig)
 fig,ax=plt.subplots(figsize=(8.27,11.69));ax.axis('off');ax.set_xlim(0,10);ax.set_ylim(0,10);ax.set_title('RF, optical and pulse-thermal control architecture',fontsize=13)
 def box(x,y,s):ax.add_patch(Rectangle((x,y),2.3,.9,fill=False,ec='#154c79',lw=1.5));ax.text(x+1.15,y+.45,s,ha='center',va='center',fontsize=9)
 box(.2,7.8,'5 GHz input');box(3.8,7.8,'LC resonator');box(7.4,7.8,'EO signal ring');box(.2,5.7,'Laser + modulator');box(3.8,5.7,'Pump ring');box(7.4,5.7,'Optical output');box(3.8,3.5,'Cold thermal sink');box(.2,3.5,'Pulse controller');box(7.4,3.5,'Monitor / interlock')
 for p,q in [((2.5,8.25),(3.8,8.25)),((6.1,8.25),(7.4,8.25)),((2.5,6.15),(3.8,6.15)),((6.1,6.15),(7.4,6.15)),((4.95,6.6),(4.95,7.8)),((4.95,5.7),(4.95,4.4)),((2.5,3.95),(3.8,3.95)),((7.4,3.95),(6.1,3.95))]:ax.add_patch(FancyArrowPatch(p,q,arrowstyle='->',mutation_scale=12,color='#154c79'))
 ax.text(5,2.2,'Control: smooth rise / plateau / fall; maximum temperature interlock.\nPump input power and cold absorbed power are separate quantities.\nNo autonomous energy gain or fabricated-device certification.',ha='center',fontsize=10)
 pdf.savefig(fig);plt.close(fig)
# Editable geometry with rings in native circles (SVG units um).
s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="-120 -100 240 200">','<g fill="none" stroke-width="0.25">']
for x in [-cx,cx]:
 for r in [R+w/2,R-w/2]:s.append(f'<circle cx="{x}" cy="0" r="{r}" stroke="#154c79"/>')
 for r in [R-4,R-7]:s.append(f'<circle cx="{x}" cy="0" r="{r}" stroke="#b97020" stroke-dasharray="1 0.6"/>')
s.append(f'<rect x="-115" y="{R+w/2+g["bus_gap_trial"]}" width="230" height="{g["bus_width_trial"]}" stroke="#154c79"/>');s+=['</g>','</svg>'];(P/'figures/device_layout_v11.svg').write_text('\n'.join(s))
