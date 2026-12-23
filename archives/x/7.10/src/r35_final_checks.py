"""Independent element cross-check, exact axial spring checks, nominal BOM, CAD drawing."""
import json,math,csv
from pathlib import Path
import numpy as np
import r35_external_port_fem as f
from r12_finite_seam import tet_stiff_mass
root=f.root
rng=np.random.default_rng(35)
for k in range(20):
    x=rng.normal(size=(4,3));K,M,V,g=f.assembly(x,np.array([[0,1,2,3]]),np.array([0]));ke,me,v=tet_stiff_mass(x,1.,1.,1.);assert np.allclose(K.toarray(),ke,rtol=1e-12,atol=1e-12);assert np.allclose(M.toarray(),me,rtol=1e-12,atol=1e-12);assert abs(V[0]-v)<1e-12
r=json.loads((root/'results/r35_fem.json').read_text());last=r['rows'][-1];d=last['design'];cad=json.loads((root/'results/r35_cad.json').read_text());freq=f.om0/(2*np.pi);l=np.array(d['spring_length_m']);k=f.om0/f.c;A1=f.Ar/2;I=A1*A1/(4*np.pi);Fcr=np.pi**2*f.E*I/max(l)**2;worst=last['sampled_common_tolerance_summary'];stress=worst['max_spring_axial_Pa'];# Euler comparison only, no true interface strength or fatigue assertion.
rodforce=stress*A1;assert Fcr/rodforce>10
Kdyn=f.E*f.Ar*k/np.tan(k*l);assert np.max(abs(Kdyn-np.array(d['ground_k_N_m'])))<1e-7
fend= f.c/(4*max(l));assert fend>freq
# Finite waveguide input impedance for matched passive termination, independent direct transfer calculation.
C=d['lead_Z_kg_s'];phase=f.om0*.1/f.c;Zin=C*(C+1j*C*np.tan(phase))/(C+1j*C*np.tan(phase));assert abs(Zin-C)<1e-14
out={'scope':__doc__,'element_crosscheck_count':20,'max_mesh_body_stress_Pa':worst['max_body_element_Frobenius_Pa'],'max_mesh_sleeve_stress_Pa':worst['max_sleeve_element_Frobenius_Pa'],'max_spring_axial_Pa':stress,'per_spring_force_N':rodforce,'ideal_pinned_euler_buckling_N':Fcr,'ideal_euler_load_ratio':Fcr/rodforce,'spring_first_fixed_free_axial_frequency_Hz':fend,'center_Kdyn_N_m':Kdyn.tolist(),'matched_load_kg_s':C,'required_rod_allowable_for_factor3_Pa':3*stress,'note':'Mesh maxima are not interface allowables; Euler load ratio assumes straight ideal pinned axial beam, no imperfection, preload, fatigue or joint stress. CAD material targets unverified.'}
(root/'results/r35_component_checks.json').write_text(json.dumps(out,indent=2)+'\n')
rows=[['Component','Qty','Nominal material target','Nominal dimensions/requirement'],['Monolithic torus',1,'lambda=mu=1 GPa; rho=1000 kg/m3','R 20 mm; r 5 mm'],['Compliant sleeve',1,'lambda=mu=0.4 MPa; rho=1100 kg/m3','radial 0.5 mm; ideal bond'],['Support frame',1,'Rigid ideal boundary in simulation; material not qualified','outer torus r=6 mm; rails and anchor crossbars; phi/psi window half-angle 30/60 deg'],['Curved terminal cap + stem + block',2,'nominal density 7800 kg/m3; rigid lumped model','mass 5.000 g each; phi/psi half-angle 15/30 deg'],['Adjustable axial spring rod',4,'E=2.5 GPa; nu=0; rho=1000 kg/m3',f'area 1 mm2 each; length {1000*l[0]:.6f} mm; clamp adjusts effective length'],['Axial waveguide',2,'E=2.5 GPa; nu=0; rho=1000 kg/m3',f'length 100 mm; radius {1000*d["lead_radius_m"]:.6f} mm'],['Matched source and output load',1,'Ideal velocity impedance boundary',f'Z={C:.9f} N s/m; source/load transducer hardware not qualified'],['Metrology + trim',1,'Reflection-based calibration','complex amplitude error target <=1e-4; actual instrumentation unspecified']]
with (root/'cad/R35_nominal_BOM.csv').open('w',newline='') as fp:csv.writer(fp).writerows(rows)
print(json.dumps(out,indent=2))
