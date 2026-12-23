import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,FancyArrowPatch
fig,ax=plt.subplots(figsize=(11,6));ax.set(xlim=(0,16),ylim=(0,9));ax.axis('off')
def box(x,y,w,h,t,c='#eaf1f7'):
 ax.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor='#26475a'));ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=8.5)
def ar(x,y,u,v,c='#aa4c24',ls='-'):
 ax.add_patch(FancyArrowPatch((x,y),(u,v),arrowstyle='-|>',mutation_scale=11,color=c,linestyle=ls,linewidth=1.4))
ax.text(.3,8.5,'R07 | Nonlocal fluorescence and monitored energy ledger',fontsize=15,weight='bold')
box(.3,7,2.1,.85,'1020.45 nm\n20 W optical cap');box(2.8,7,2.2,.85,'Isolator + AM/PM');box(5.4,7,2,.85,'1.2% coupler');box(8,7,3,.85,'24 x 24 x 5 mm\nrectangular slab','#e0f3ed');box(11.6,7,3.9,.85,'Dual 4f relay (ideal)\n250 mm focal length');
for x,u in [(2.4,2.8),(5,5.4),(7.4,8),(11,11.6)]:ar(x,7.42,u,7.42)
ar(13.55,7,13.55,6.25);ar(13.55,6.25,6.4,6.25);ar(6.4,6.25,6.4,7)
box(8,4.8,3,1,'Warm spectral dump\nreturn fraction monitor','#fff0d6');ar(9.5,7,9.5,5.8,'#a98129');box(11.6,4.8,3.9,1,'Multi-view fluorescence\nspectrum + calibrated power');ar(11,5.3,11.6,5.3,'#278080');box(.3,4.8,3.7,1,'Incident / reflected / transmitted\nPD + phase-lock detector');ar(6.4,6.25,4,5.3,'#63538d','--')
box(.3,2.8,4.8,1,'Controller: power clamp, phase servo,\nwatchdog and independent hard trip');ar(2.15,4.8,2.15,3.8,'#63538d');ar(3.2,3.8,3.9,7,'#63538d','--');box(5.6,2.8,4.8,1,'Calibrated cold temperature field\n+ reference calorimetry');ar(9.5,4.8,8,3.8,'#278080','--');box(10.9,2.8,4.6,1,'Vacuum / contamination / interlocks\netalon/AR + damage limits');ar(13.05,4.8,13.05,3.8,'#63538d','--');ar(5.6,3.3,5.1,3.3,'#63538d');
ax.text(.3,1.8,'Cold-zone ledger: local pump absorption, radiative emission, nonlocal resonant + impurity absorption,\nthermal conduction, external radiation and escaped-photon return. Warm optical losses are separate.',fontsize=9)
ax.text(.3,.75,'Acceptance: measured tensor and spectra; spatial transport; AR or etalon locking; phase/aperture qualification;\ncalorimetry and component safety. Functional model blueprint, not fabrication or qualified electronics.',fontsize=9,color='#526271')
fig.tight_layout();fig.savefig('r07_blueprint.pdf',bbox_inches='tight')
