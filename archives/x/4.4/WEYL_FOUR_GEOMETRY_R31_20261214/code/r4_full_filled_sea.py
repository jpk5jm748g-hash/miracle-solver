#!/usr/bin/env python3
"""Independent full finite-volume many-electron Slater drive (all k_y,k_z blocks).

Exact Peierls 4xLy magnetic cross-section and Lz longitudinal ring. Each of the
L_y*L_z 8x8 blocks starts with ALL negative-energy orbitals occupied. The
unitary midpoint exponential propagates them under actual time-dependent
Hamiltonians; final particle/hole expectations are summed over ALL blocks.
"""
import csv,json,math
from pathlib import Path
import numpy as np
from r4_finite_flux_anomaly import evolve_occupied,wrap,ROOT,DATA

LY=4; LZ=24; ALPHA=0.173
D_PHI=2*math.pi/LZ

def main():
    out=[]
    for theta in (0.0,):
        for T in (120.,360.):
            for j in range(LY):
                ky=(2*math.pi*j+theta)/LY
                for n in range(LZ):
                    q0=float(wrap(2*math.pi*(n+ALPHA)/LZ))
                    r=evolve_occupied({'ky':ky,'q0':q0},T,steps=(540 if T==120. else 900))
                    out.append({'theta':theta,'T':T,'ky':ky,'n':n,'q0':q0,**r})
            print('FINISHED', 'theta',theta,'T',T,flush=True)
    sums=[]
    for theta in (0.,):
        for T in (120.,360.):
            sub=[r for r in out if r['theta']==theta and r['T']==T]
            p=sum(r['particles'] for r in sub)
            h=sum(r['holes'] for r in sub)
            initial=sum(r['initial_rank'] for r in sub)
            final=sum(r['final_rank'] for r in sub)
            unitary=max(r['norm_error'] for r in sub)
            assert len(sub)==LY*LZ
            assert initial==final
            assert p>=LY-1e-8 and h>=LY-1e-8
            assert abs(p-h)<1e-8
            assert unitary<3e-9
            sums.append({'boundary_twist':theta,'T':T,'blocks':len(sub),
               'initial_filled_rank':initial,'final_negative_rank':final,
               'total_particles':p,'total_holes':h,'max_gram_error':unitary,
               'finite_T_excess_over_index':p-LY})
    with (DATA/'r4_complete_slater_transport.json').open('w') as f:json.dump({'parameters':{'LY':LY,'LZ':LZ,'alpha':ALPHA,'delta_phi':D_PHI},'summary':sums},f,indent=2)
    with (DATA/'r4_complete_slater_blocks.csv').open('w',newline='') as f:
        fields=['theta','T','ky','n','q0','initial_rank','final_rank','particles','holes','norm_error','steps']
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
        for r in out:writer.writerow({k:r[k] for k in fields})
    for r in sums:print('PASS full Slater',json.dumps(r),flush=True)

if __name__=='__main__':main()
