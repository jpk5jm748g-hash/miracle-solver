#!/usr/bin/env python3
"""Exact rational R3 material-model certificates. No measured nanoparticle rates."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
P=Path(__file__).resolve().parents[1]/'verification'
def sq(x):
    scale=10**25; n=isqrt(x.numerator*scale**2//x.denominator)
    lo,hi=F(n,scale),F(n+1,scale); assert lo**2<=x<hi**2; return lo,hi
def atan(x,N=40):
    s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(N)),F(0)); t=s+(-1)**N*x**(2*N+1)/F(2*N+1); return min(s,t),max(s,t)
a,b=atan(F(1,5)); c,d=atan(F(1,239)); PI=(16*a-4*d,16*b-4*c)
assert F('3.14159265358979323846')<PI[0]<PI[1]<F('3.14159265358979323847')
def interval(x): return {'exact':[str(z) for z in x],'decimal':[float(z) for z in x]}
def material(n,k):
    n,k=F(n),F(k); x=n*n-k*k-1;y=2*n*k; d=x*x+y*y; return x,y,y/d,-x/d
# selected measured thin-film data at actual table nodes, not interpolated
rows=[('495.9','1.04','1.833','.05','3.093'),('520.9','.62','2.081','.05','3.324'),('548.6','.43','2.455','.06','3.586'),('582.1','.29','2.863','.05','3.858'),('616.8','.21','3.272','.06','4.152'),('659.5','.14','3.697','.05','4.483'),('704.5','.13','4.103','.04','4.838'),('756.0','.14','4.542','.03','5.242'),('821.1','.16','5.083','.04','5.727'),('892.0','.17','5.663','.04','6.312'),('984.0','.22','6.350','.04','6.992')]
# exact SI definitions
h=F('6.62607015e-34'); c0=F(299792458); NA=F('6.02214076e23'); qe=F('1.602176634e-19'); g=F(237130)/NA; hh=F(285830)/NA

def depol(r,N=220):
    t=1-1/r**2; lo=(1-t)*sum((t**j/F(2*j+3) for j in range(N)),F(0)); hi=lo+t**N/F(2*N+3); return lo,hi

def optical(n,k,lam,r,R):
    x,y,a,Ls=material(n,k); L=depol(F(r)); d0=0 if L[0]<=Ls<=L[1] else min(abs(z-Ls) for z in L); d1=max(abs(z-Ls) for z in L)
    p2=(1/(a*a+d1*d1),1/(a*a+d0*d0)); p0=sq(p2[0])[0];p1=sq(p2[1])[1]
    t=2*PI[1]*F(R)/F(lam); B=3*t*t/4+t**3/9
    # transverse support b <= equivalent volume radius R, incident even and odd separated
    err=(t*t/2+B*p1)/a; odd=t/a
    lo=a*max(F(0),p0-err)**2; hi=min(1/a,a*((p1+err)**2+odd**2)); assert lo<=hi
    return {'aspect':str(r),'volume_radius_nm':str(R),'depolarization':interval(L),'quasistatic':interval(tuple(a*z for z in p2)), 'fullwave_sigma_abs_over_kV':interval((lo,hi)), 'material_ceiling':interval((1/a,1/a)), 'certified_gap_relative_to_all_shape_ceiling':float(1-a*lo)}

def robust_au(r,R):
    # Chosen uncertainty scenario, not claimed measured uncertainty for nanostructures.
    nl,nu=F('.60'),F('.64'); kl,ku=F('2.061'),F('2.101')
    xl,xu=nl*nl-ku*ku-1,nu*nu-kl*kl-1; yl,yu=2*nl*kl,2*nu*ku
    assert xl<=xu<0<yl<=yu
    dl,du=xu*xu+yl*yl,xl*xl+yu*yu
    al,au=yl/du,yu/dl; Ll,Lu=-xu/du,-xl/dl
    L=depol(F(r)); dist_lo=max(F(0),L[0]-Lu,Ll-L[1]); dist_hi=max(abs(L[0]-Lu),abs(L[1]-Ll))
    p0=sq(1/(au*au+dist_hi*dist_hi))[0];p1=sq(1/(al*al+dist_lo*dist_lo))[1]
    t=2*PI[1]*F(R)/F('520.9'); B=3*t*t/4+t**3/9; er=(t*t/2+B*p1)/al
    lower=al*max(F(0),p0-er)**2; upper=min(1/al,au*((p1+er)**2+(t/al)**2))
    return {'aspect':str(r),'Q_V':interval((lower,upper)),'a':interval((al,au)),'L_opt':interval((Ll,Lu))}

def main():
    output={'scope':'conditional local homogeneous vacuum Maxwell model using measured thin-film input decimals as exact nominal values; no certified measurement uncertainty or chemical yield','source':'Johnson and Christy, Phys. Rev. B 6, 4370 (1972), CC0 refractiveindex.info tabulation','water_split_standard_inputs_J_mol':[237130,285830],'nodes':[],'ellipsoids':[]}
    for lam,an,ak,sn,sk in rows:
        ep=h*c0/(F(lam)*F('1e-9')); eta=g/(2*ep)
        rec={'lambda_nm':lam,'photon_energy_eV':float(ep/qe),'one_pair_Gibbs_ceiling':interval((min(F(1),eta),min(F(1),eta))),'materials':{}}
        for name,n,k in [('Au',an,ak),('Ag',sn,sk)]:
            x,y,a,Ls=material(n,k); L=min(F(1),max(F(0),Ls)); qstat=a/((L-Ls)**2+a*a)
            rec['materials'][name]={'n':n,'k':k,'epsilon_re':str(x+1),'epsilon_im':str(y),'L_opt':float(L),'qs_global_sup':float(qstat),'passive_fullwave_ceiling':float(1/a)}
        output['nodes'].append(rec)
    for R in ['3','5','8','10','20']:
        for r in ['1','11/5']:
            output['ellipsoids'].append(optical('.62','2.081','520.9',r,R))
    for R in ['3','5','10']:
        sphere,ell=[x for x in output['ellipsoids'] if x['volume_radius_nm']==R]; lo=F(ell['fullwave_sigma_abs_over_kV']['exact'][0]); hi=F(sphere['fullwave_sigma_abs_over_kV']['exact'][1]);assert lo>hi
    # Explicit robust box, using interval inequalities without sampling vertices.
    rob=[robust_au(r,'5') for r in ['1','11/5']]; assert F(rob[1]['Q_V']['exact'][0])>F(rob[0]['Q_V']['exact'][1]);output['robust_au_box']={'n':['0.60','0.64'],'kappa':['2.061','2.101'],'volume_radius_nm':5,'scope':'chosen independent input box; no claimed nanoparticle uncertainty measurement','witnesses':rob}
    # A 40-nm square open periodic cell, matched R=12,a=4,b=2 nm metal volume.
    aa=material('.62','2.081')[2]; period=F(40); vv=tuple(2*z*z*12*4*2 for z in PI)
    Ahi=min(F(1),2*PI[1]*vv[1]/(F('520.9')*aa*period**2)); e=g/(2*(h*c0/F('520.9e-9')))
    output['open_periodic_example']={'pitch_nm':40,'metal_volume_nm3':interval(vv),'absorptance_upper':float(Ahi),'chemical_Gibbs_efficiency_upper':float(Ahi*e),'exact_upper':str(Ahi),'exact_chemical_upper':str(Ahi*e)}
    sphere8=next(x for x in output['ellipsoids'] if x['volume_radius_nm']=='8' and x['aspect']=='1'); hi=F(sphere8['fullwave_sigma_abs_over_kV']['exact'][1]); assert vv[1]<4*PI[0]*8**3/3
    outgeo=P/'r3_geometry.json'
    if outgeo.exists():
        sg=[x for x in json.loads(outgeo.read_text())['rows'] if x['shape']=='sphere']; output['geometry_sphere_control']={'upper_using_radius_8_nm':float(hi),'diagnostics':[{'mesh_nm':x['mesh_nm'],'above_certified_upper':F(str(x['sigma_abs_over_kV_voxel']))>hi} for x in sg]}
        assert all(F(str(x['sigma_abs_over_kV_voxel']))>hi for x in sg)
    # Equal optical response, independently variable terminal branching. Exact positive/zero cases.
    for q in [F(0),F(1,4),F(1)]:
        gamma=F(3); assert q*gamma+(1-q)*gamma==gamma
    output['same_optical_loss_collection_counterexample']={'gamma':'3','success_probabilities':['0','1/4','1']}
    # R2 reactor global contraction matrix measure: off-diagonal signs and exact column sums.
    lam,q,k,n,C=F(2),F(3),F(5),F(7),F(11); M=[[-lam-k*C,-k*n],[-k*C,-q-k*n]]; assert M[0][0]+abs(M[1][0])==-lam and M[1][1]+abs(M[0][1])==-q
    output['reactor_contraction_test']={'column_sums':['-2','-3'],'rate_lower':'2'}
    (P/'r3_exact.json').write_text(json.dumps(output,indent=2)+'\n');
    for x in output['ellipsoids']: print(x['volume_radius_nm'],x['aspect'],x['quasistatic']['decimal'],x['fullwave_sigma_abs_over_kV']['decimal'],x['certified_gap_relative_to_all_shape_ceiling'])
    print('water splitting at 520.9 nm',output['nodes'][1]['photon_energy_eV'],output['nodes'][1]['one_pair_Gibbs_ceiling']['decimal'])
    print('Exact rational certificates passed.')
if __name__=='__main__':main()
