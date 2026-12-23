"""Nested orthogonal thin-loop pairs, ideal design and rigorous clearance lower bound."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from scipy.constants import mu_0
from fractions import Fraction as F
import json
R=[.25,.28,.31];N=100;a=.005;gain=np.array([mu_0*N/r*(4/5)**1.5 for r in R]);I=50e-6/gain
# sqrt(5)>2.236 exactly since (559/250)^2<5.
assert F(559,250)**2<5
clear=F(559,250)*F(3,100)/2-F(1,100)
fig=plt.figure(figsize=(10.5,6.2));ax=fig.add_axes([.04,.16,.53,.72],projection='3d');t=np.linspace(0,2*np.pi,361);cols=['#236c99','#a26a35','#2b806b']
for axis,r,c in zip(range(3),R,cols):
 for sign in [-1,1]:
  v=np.zeros((3,len(t)));v[axis]=sign*r/2;ix=[i for i in range(3) if i!=axis];v[ix[0]]=r*np.cos(t);v[ix[1]]=r*np.sin(t);ax.plot(*v,c=c,lw=2)
ax.scatter([0],[0],[0],s=35,c='k');ax.set(xlabel='x (m)',ylabel='y (m)',zlabel='z (m)',xlim=(-.36,.36),ylim=(-.36,.36),zlim=(-.36,.36));ax.set_box_aspect((1,1,1));ax.view_init(23,33)
bx=fig.add_axes([.59,.15,.38,.73]);bx.axis('off');bx.set_xlim(0,1);bx.set_ylim(0,1)
for j,(r,c,g,i) in enumerate(zip(R,cols,gain,I)):
 y=.87-.18*j;bx.add_patch(Rectangle((.02,y-.10),.95,.145,ec=c,fc='white',lw=1.5));bx.text(.045,y+.014,f'{"XYZ"[j]} pair  |  R = spacing = {r*1000:.0f} mm',color=c,weight='bold',fontsize=10);bx.text(.045,y-.047,f'100 turns/coil;  {g*1e6:.3f} µT/A;  {i:.6f} A at 50 µT',fontsize=9)
bx.text(.03,.28,'Centerline shell radii = √5 R / 2\nWinding-envelope radius ≤ 5 mm\nAdjacent winding clearance ≥ 23.54 mm',fontsize=10,linespacing=1.55)
bx.text(.03,.095,'Each winding envelope: solid torus.\nIndependent phase controls: T³ (AC tests).\nAxial reversal: Z₂; Gaussian noise ledger.',fontsize=9,linespacing=1.5)
fig.text(.045,.95,'R11 | Clearance-certified nested coil concept',size=17,weight='bold',color='#173345');fig.text(.045,.045,'Thin-loop magnetic gains only; actual winding pack, leads, supports, thermal behavior and sample-volume mapping require engineering.',fontsize=9)
fig.savefig('r11_blueprint.pdf');fig.savefig('r11_blueprint.svg');plt.close(fig)
json.dump({'radii_m':R,'spacing_m':R,'turns_per_coil':N,'winding_envelope_radius_m':a,'gains_T_A':gain.tolist(),'currents_A':I.tolist(),'exact_clearance_lower_m':[clear.numerator,clear.denominator],'status':'winding envelope geometry only; ideal center fields, no built hardware'},open('r11_blueprint.json','w'),indent=2)
