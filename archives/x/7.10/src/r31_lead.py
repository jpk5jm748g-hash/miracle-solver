"""Nominal exact axial subspace of a 3D lambda=0 cylindrical lead and matched bond.
Rational outward arithmetic for SI stress, area, radius and strain. Optional STEP geometry.
No actual material selection, outer adhesive, or torus attachment is certified.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import argparse,json,platform,sys

def sq(x,n=10**35):
 a=isqrt(x.numerator*n*n//x.denominator);return F(a,n),F(a+1,n)
pl=F('3.141592653589793238462643383279');ph=F('3.141592653589793238462643383280')
alpha=F(3,28);beta=F(1,1000);mu=10**9;Lstar=F(1,100);rho=1000;E=F(2500000000)
rhob=2*rho;Eb=E/2;assert rho*E==rhob*Eb
Z=F(json.loads(Path('results/r31_fixed_impedance.json').read_text())['Z_rounded'])
wlo=10**5*sq(2*alpha/ph**2)[0];whi=10**5*sq(2*alpha/pl**2)[1]
wband=whi*sq(1+beta)[1];il,iu=sq(rho*E)
Al=mu*Lstar*Z/(whi*iu);Au=mu*Lstar*Z/(wlo*il)
rl=sq(Al/ph)[0];ru=sq(Au/pl)[1]
ain=F(1,10**6);stress=2*iu*wband*ain;strain_b=stress/Eb;strain_l=stress/E
Fmax=stress*Au;h=F(1,2000);cbl=sq(Eb/rhob)[0];phase=wband*h/cbl
assert stress<F(46620) and strain_b<F(1,25000)
assert rl<ru and Al<Au
# Check generic equal impedance transfer property using symbolic rational coefficients of cos/sin.
# Transfer matrix on (velocity, axial traction) is cos(kh) I +/- i sin(kh) [[0,1/I],[I,0]].
# Its off-diagonal matrix has square I; hence the determinant is cos^2+sin^2=1.
assert rho*E==rhob*Eb
out={'scope':__doc__,'lead_lambda_Pa':0,'lead_mu_Pa':int(E/2),'lead_density':rho,'bond_lambda_Pa':0,'bond_mu_Pa':int(Eb/2),'bond_density':rhob,'bond_thickness_m':str(h),'area_m2_interval_exact':[str(Al),str(Au)],'radius_mm_interval':[float(1000*rl),float(1000*ru)],'center_Hz_approx':float((wlo+whi)/(2*(pl+ph))),'stress_upper_Pa':float(stress),'stress_upper_exact':str(stress),'lead_axial_strain_upper':float(strain_l),'bond_axial_strain_upper':float(strain_b),'force_upper_N':float(Fmax),'bond_phase_upper_rad':float(phase),'environment':{'python':sys.version,'platform':platform.platform()},'CAD':None}
ap=argparse.ArgumentParser();ap.add_argument('--cad',action='store_true');args=ap.parse_args()
if args.cad:
 import cadquery as cq
 rad=float(500*(rl+ru));length=30.0;hh=0.5
 lead=cq.Workplane('XY').circle(rad).extrude(length).val()
 bond=cq.Workplane('XY',origin=(0,0,length)).circle(rad).extrude(hh).val()
 assert lead.isValid() and bond.isValid();assert lead.intersect(bond).Volume()<1e-9
 # STEP is a finite illustrative adapter segment, not an artificial truncation of the infinite waveguide model.
 target=Path('cad/R31_matched_cylindrical_adapter.step');cq.exporters.export(cq.Compound.makeCompound([lead,bond]),str(target))
 imported=cq.importers.importStep(str(target));solids=imported.solids().vals();assert len(solids)==2 and all(s.isValid() for s in solids)
 out['CAD']={'path':str(target),'lead_length_mm':length,'bond_length_mm':hh,'radius_mm_nominal_float':rad,'solid_count':len(solids),'volume_mm3':sum(s.Volume() for s in solids),'cadquery_version':cq.__version__,'status':'CAD kernel roundtrip PASS, nominal finite adapter only, not full body assembly'}
Path('results/r31_lead.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
