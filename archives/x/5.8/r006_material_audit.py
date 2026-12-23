"""Recover actual fixed-cell Na and Al results, verify artifact SHA-256 and
produce model-only harmonic integrals and exact ZPE outer brackets."""
import hashlib,zipfile,json,math,re,itertools
from pathlib import Path
from fractions import Fraction as F
from r006_ifc import parse,ART,ROOT
from r006_al_integrate import parse_case
import numpy as np

def read_art(aid,sha):
    p=ROOT/f'github-actions-artifact-{aid}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    z=zipfile.ZipFile(p);assert z.testzip() is None;return z
AL=[('7.5',4,15683909965,'e30859a9d7c20d274f6d28f3d1e322b51ab1c194f00f450064c12c0336a2e4d3'),('6.75',4,15684370928,'107de00a40270c8c5ecebdd4988affa1ccc29304da20983cd071db3a94cfbe13')]
NA=[('cI16',15683628232,'9fc0392d1427d2cfa06e81797e00ed5d0fd6cea007a1c6abfdaa6b404a4ab4a1',47031188005,.01),('hP4',15683128852,'c973bacc3b6fdee2adfdd48d685b67921091da005548b20df9c4da432ef64e15',47031188005,.01),('fcc',15683908944,'f64c0ae6a9a879f278a4f5a4720323588f70f40c98516755f164e1f0cbfab9e3',47031707608,.02),('bcc',15683163794,'e5d6bc5792813b5cec189290658e6139d1db2c3e8a448c475bf6fd7a70fe0288',47031707608,.02)]
NA2=[('cI16',15684381288,'8c469317c858577f1493c42bc75db95765a0f12151e1920fcbe002cf2dce3df5',47031707608,.02),('hP4',15684141399,'7d1954b8943660a40a4cbf73ebe4fbfbee9f09047f285d75a35adb6e55c90431',47031707608,.02)]

def na_data(items):
    rows=[]
    for phase,aid,sha,run,sigma in items:
        with read_art(aid,sha) as z:
            d=json.loads(z.read('results.json'));assert len(d)==4
            for row in d:
                assert row['phase']==phase
                V=int(row['V_A3_atom']);out=z.read(f'{phase}{V}.out').decode();assert 'JOB DONE.' in out and 'convergence has been achieved' in out
                inp=z.read(f'{phase}{V}.in').decode();assert f'degauss={sigma:.2f}' in inp
                rows.append(dict(row,run=run,artifact=aid,sha256=sha,degauss_Ry=sigma))
    return rows

def al_data():
    a=[]
    for alat,q,aid,sha in AL:
        d=parse_case(alat,q,aid,sha);d['q2r_status']='success';d['dense_k']=24
        with read_art(aid,sha) as z:
            assert all('JOB DONE.' in z.read(f'{s}.out').decode() for s in ['dense','coarse','ph','q2r','matdyn'])
            vals=re.findall(r'Broadening\s+([\d.]+) lambda\s+([\d.]+) dos\(Ef\)\s+([\d.]+) omega_ln \[K\]\s+([\d.]+)',z.read('lambda').decode());assert len(vals)==10
            v=[]
            for sig,l,dos,w in vals:
                sig,l,dos,w=map(float,(sig,l,dos,w)); assert math.isfinite(l+w) and l>=0 and w>0
                m={}
                for mu in [.08,.10,.13]:
                    den=l-mu*(1+.62*l);m[str(mu)]=w/1.2*math.exp(-1.04*(1+l)/den) if den>0 else None
                v.append(dict(width_Ry=sig,lambda_QE=l,DOS=dos,omega_log_K=w,McMillan_AD_prefactor_estimate_K=m))
            d['QE_matdyn']=v;d['matdyn_warning_IEEE_INVALID_FLAG']='IEEE_INVALID_FLAG' in z.read('matdyn.out').decode();a.append(d)
    return a

def nuclear():
    r=[];mass=F('10947.356803978071');ry=F('13.605693122994');kb=8.617333262145e-5
    for aid,dig in ART:
        co,_=parse(aid,dig);D=co[(0,0,0)];trace=sum(D[i,i] for i in range(6));U=max(sum(abs(c[i,j]) for c in co.values() for j in range(6)) for i in range(6))
        zlo2=ry*ry*trace*trace/(4*mass*U);zhi2=ry*ry*6*trace/(4*mass)
        lo=F(math.floor(math.sqrt(float(zlo2))*1000),1000);hi=F(math.ceil(math.sqrt(float(zhi2))*1000),1000)
        assert lo*lo<=zlo2 and hi*hi>=zhi2
        rows=[];ns=np.array(list(co));cs=np.array(list(co.values()),float)
        for n in [8,16,32]:
            q=np.array(list(itertools.product((np.arange(n)+.5)/n,repeat=3)))
            eig=np.linalg.eigvalsh(np.einsum('qr,rij->qij',np.exp(2j*np.pi*q@ns.T),cs,optimize=True));assert eig.min()>0
            energy=float(ry)*np.sqrt(eig/float(mass));f={}
            for T in [0,300,1000]:
                a=energy/2
                if T:a=a+kb*T*np.log(-np.expm1(-energy/(kb*T)))
                f[str(T)]=float(a.sum(axis=1).mean())
            rows.append(dict(mesh=n,minimum_force_eigenvalue=float(eig.min()),free_energy_eV_per_cell=f))
        r.append(dict(artifact=aid,exact_ZPE_eV_outer_interval=[str(lo),str(hi)],numerical_midpoint_quadrature=rows))
    return r
if __name__=='__main__':
    a=al_data();n=na_data(NA+NA2);u=nuclear();same=[r for r in n if r['run']==47031707608]; assert len(same)==16
    scan=[]
    for P in [100,150,200,250,300]:
        cand=[dict(phase=r['phase'],V_A3_atom=r['V_A3_atom'],H_eV_atom=r['energy_Ry_atom']*13.605693122994+P*r['V_A3_atom']*0.006241509074460763) for r in same]
        best=min(x['H_eV_atom'] for x in cand); phases={p:min(x['H_eV_atom'] for x in cand if x['phase']==p)-best for p in ['bcc','fcc','cI16','hP4']}
        scan.append(dict(pressure_GPa=P,relative_sampled_enthalpies_eV_atom=phases,winner=min(cand,key=lambda x:x['H_eV_atom'])))
    result=dict(Al=a,Na=n,diamond=u,Na_sampled_enthalpy=scan)
    (ROOT/'r006_material_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    for x in a:print(x['alat_bohr'],'QE lambda first four',[(y['width_Ry'],y['lambda_QE'],y['McMillan_AD_prefactor_estimate_K']['0.1']) for y in x['QE_matdyn'][:4]],'flag',x['matdyn_warning_IEEE_INVALID_FLAG'])
    print('Na rows',len(n));print('diamond',u)
