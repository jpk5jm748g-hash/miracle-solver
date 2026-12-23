#!/usr/bin/env python3
"""R49 independent finite-GAP Dirichlet benchmark on the retained cylindrical
annulus. Six smooth, grounded-gap electrode boundary traces, three-phase
calibration and four independent FD grids. THIS IS NOT FULL CURL MAXWELL.
All quantities dimensionless in units a=1um until diagnostics.
"""
import json, time
from pathlib import Path
import numpy as np
import compute_R48_finite_electrodes as old
P=Path(__file__).resolve().parent
GAP_FRAC=0.12
RAMP_FRAC=0.04

def taper(u):
    u=np.clip(u,0.,1.)
    return u*u*(3.-2.*u)

def patch(frac):
    """C1 patch-plateau with positive grounded-gap width GAP_FRAC.
    Gaps have open total width GAP_FRAC-2*RAMP_FRAC > 0.
    """
    f=np.mod(frac,1.)
    return taper((f-(GAP_FRAC/2-RAMP_FRAC))/RAMP_FRAC) * taper(((1-GAP_FRAC/2+RAMP_FRAC)-f)/RAMP_FRAC)

def finite_gap_trace(which,rv,tv,zv,side):
    ftheta=np.mod(tv,2*np.pi)*old.PATCH_T/(2*np.pi)
    # Patches exactly half-turn paired (even numbers of sectors)
    tcenter=(np.floor(ftheta)+0.5)*2*np.pi/old.PATCH_T
    wt=patch(ftheta)
    if side in ('inner','outer'):
        fz=np.clip((zv+old.Z)/(2*old.Z)*old.PATCH_Z,0,old.PATCH_Z-1e-12)
        zcenter=-old.Z+(np.floor(fz)+0.5)*2*old.Z/old.PATCH_Z
        radius=np.full_like(tcenter,old.b if side=='inner' else old.L)
        return old.analytic(radius,tcenter,zcenter)[which]*wt*patch(fz)
    else:
        fr=np.clip((rv-old.b)/(old.L-old.b)*old.PATCH_R,0,old.PATCH_R-1e-12)
        rcenter=old.b+(np.floor(fr)+0.5)*(old.L-old.b)/old.PATCH_R
        height=np.full_like(tcenter, -old.Z if side=='bottom' else old.Z)
        return old.analytic(rcenter,tcenter,height)[which]*wt*patch(fr)

old.segmented_trace=finite_gap_trace

if __name__=='__main__':
    vals=[]
    grids=[(42,36,19),(60,48,25),(84,72,33),(120,96,49)]
    for grid in grids:
        st=time.monotonic()
        row,*_=old.solve(*grid,mode='segmented',calibrate=True)
        vals.append(row)
        print('grid',grid,'seconds',round(time.monotonic()-st,1),
              'E_J',row['calibration']['mesh_averaged_electric_energy_J'],
              'f',row['calibration'].get('Floquet_secular_fraction'),flush=True)
        (P/'finite_gap.json').write_text(json.dumps({'gap_fraction':GAP_FRAC,
          'ramp_fraction':RAMP_FRAC,
          'physical_gap_boundary_definition':'C1 voltage trace taper to grounded Dirichlet gaps; not a solved dielectric/metal port',
          'geometry':'a=1 micron,b/a=0.5,L/a=30,Z/a=2,12 angular x 12 radial x 8 axial patches',
          'finite_gap_continuum_H1_exists':True,'full_curl_Maxwell_done':False,
          'rows':vals},indent=2))
