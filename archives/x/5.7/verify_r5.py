#!/usr/bin/env python3
"""R5: exact finite-ring doublon-energy frontier and symmetry-sector Lie rank.
All algebraic certificates use SymPy integers/rationals and rank modulo primes.
The 90-point prior-pump data are *inputs*, not newly simulated here.
Units: t_h = hbar = 1.  Finite 4-site Nup=Ndown=2 Hubbard ring.
"""
import argparse, csv, json, math
from pathlib import Path
import numpy as np
from numpy.linalg import eigh, norm
import sympy as sy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import verify_r2 as R2
import verify_r3 as R3


def build_integer_data():
    """Independent integral Fock representation, using R2's basis ordering.
    Lie rank is computed on a rational invariant subspace, not numerically
    rounded eigenvectors. Exact Hubbard matrices are integer-valued.
    """
    old=R2.ring_mats()
    n=old['dim'];L=old['L']; states=old['states']; index={s:i for i,s in enumerate(states)}
    Hu=sy.diag(*[int(round(old['Hu'][i,i].real)) for i in range(n)])
    Hc=sy.Matrix(np.rint(old['hc'].real).astype(int))
    Bs=sy.Matrix(np.rint(old['hs'].imag).astype(int))
    assert Hc==Hc.T and Bs==-Bs.T
    # One-step physical lattice translation; periodic reordering of two
    # identical fermions creates a minus sign upon crossing the cut.
    Tr=sy.zeros(n)
    for i,(up,dn) in enumerate(states):
        def shift(bits,k):
            wrap=bits>>(L-1)
            shifted=((bits<<1)&((1<<L)-1))|wrap
            return shifted, (-1)**((k-1)*wrap)
        u,signu=shift(up,2); d,signd=shift(dn,2)
        Tr[index[(u,d)],i]=signu*signd
    assert Tr**4==sy.eye(n)
    # S_plus maps (Nup,Ndn)=(2,2) to (3,1), with exact CAR signs.
    target={(u,d):i for i,(u,d) in enumerate((x,y) for x in R2.bits(L,3) for y in R2.bits(L,1))}
    Sp=sy.zeros(len(target),n)
    for i,(u,d) in enumerate(states):
        for site in range(L):
            if (d>>site)&1 and not ((u>>site)&1):
                below=(1<<site)-1
                expo=u.bit_count()+(d&below).bit_count()+(u&below).bit_count()
                Sp[target[(u|(1<<site),d^(1<<site))],i]=(-1)**expo
    S2=Sp.T*Sp  # S_z=0: S_- S_+ = S^2.
    I=sy.eye(n)
    assert S2*(S2-2*I)*(S2-6*I)==sy.zeros(n)
    Ps=(S2-2*I)*(S2-6*I)/12
    Ppi=(I-Tr+Tr**2-Tr**3)/4
    P=Ps*Ppi
    assert P*P==P and P==P.T
    for M in (Hu,Hc,Bs):
        assert Tr*M==M*Tr and S2*M==M*S2
        assert P*M==M*P
    rank=int(P.trace())
    pivots=P.rref()[1]
    B=P[:,list(pivots)]; assert B.shape==(n,rank)
    G=B.T*B
    def restrict(M):
        return G.inv()*(B.T*M*B)
    hu,hc,bs=(restrict(M) for M in (Hu,Hc,Bs))
    h0=hu+hc
    d=hu/sy.Integer(32)  # Hu=8Q, D=Q/4 so Hu=32 D
    sfull=sy.Matrix(np.rint(old['S'].real*64).astype(int))/64
    s=restrict(sfull)
    # Exact kinetic ground projector (inside the invariant sector).
    K=hc
    null=(K+4*sy.eye(rank)).nullspace()
    N=sy.Matrix.hstack(*null)
    Gt=N.T*G*N
    DD=Gt.inv()*(N.T*G*d*N)
    return {'Hu':Hu,'Hc':Hc,'Bs':Bs,'S2':S2,'Tr':Tr,'Ppi':Ppi,'Ps':Ps,'P':P,
            'B':B,'G':G,'hu':hu,'hc':hc,'bs':bs,'h0':h0,'d':d,'s':s,
            'N':N,'D_Tmin':DD,'dim':rank,'n':n}


def pair_mod(M,p):
    """SymPy rational matrix -> finite-field matrix (exact reduction)."""
    ret=np.empty(M.shape,dtype=np.int64)
    for i in range(M.rows):
        for j in range(M.cols):
            r=sy.Rational(M[i,j])
            ret[i,j]=(int(r.p)%p)*pow(int(r.q)%p,-1,p)%p
    return ret


def mat_comm(x,y,p):
    A,B=x; C,D=y
    return ((A@C-B@D-C@A+D@B)%p,
            (A@D+B@C-C@B-D@A)%p)


def mod_rank_certificate(q,p):
    """Construct a sequence of 36 independent nested commutators modulo p.
    Ranks over F_p give a rigorous lower bound over Q and real numbers.
    """
    n=q['dim']; zero=sy.zeros(n)
    # X_j=-i H_j; signs do not matter for Lie rank. All are anti-Hermitian
    # in the physical Gram metric; H_s=i B_s, so iH_s=-B_s.
    generators=[(pair_mod(zero,p),pair_mod(q['hu'],p)),
                (pair_mod(zero,p),pair_mod(q['hc'],p)),
                (pair_mod(-q['bs'],p),pair_mod(zero,p))]
    echelon={}  # pivot -> normalized vector in F_p
    basis=[]; words=[]; pivots=[]
    def add(x,word):
        v=np.concatenate([x[0].reshape(-1),x[1].reshape(-1)])%p
        for k in sorted(echelon):
            if v[k]:v=(v-v[k]*echelon[k])%p
        inds=np.flatnonzero(v)
        if len(inds)==0:return False
        j=int(inds[0]); scalar=int(v[j]); v=(v*pow(scalar,-1,p))%p
        echelon[j]=v
        basis.append(x); words.append(word);pivots.append(j)
        return True
    for i,mat in enumerate(generators):add(mat,['g',i])
    cursor=0;growth=[len(basis)]; ntested=0
    while cursor<len(basis) and len(basis)<n*n:
        x=basis[cursor]
        for j in range(cursor):
            ntested+=1
            add(mat_comm(x,basis[j],p),['c',cursor,j])
            if len(basis)==n*n:break
        cursor+=1
        growth.append(len(basis))
    return {'prime':p,'rank':len(basis),'max_rank':n*n,'tested_commutators':ntested,
            'pivots':pivots,'words':words,'rank_growth':growth,
            'pivots_unique':len(set(pivots))==len(pivots)}


def energy_frontier(q,m):
    """Legendre dual of minimal energy at fixed per-site doublon D.
    In [3/16,5/16] it is exactly the kinetic-bottom affine segment.
    """
    levels,ve=eigh(m['H0']); e0=float(levels[0]);g=ve[:,0]
    D=m['D'];T=m['hc'];d0=R3.eexp(g,D)
    weights=np.abs(ve.conj().T@(-R2.Ha(m,0))@g)**2
    omega=min(float(levels[j]-e0) for j in range(1,len(levels)) if weights[j]>1e-9 and levels[j]-e0>1e-9)
    gg,psi=R3.ring_final_state(m,.42,.85,omega)
    df=R3.eexp(psi,D);sf=R3.eexp(psi,m['S'])
    qfinal=R3.eexp(psi,T)
    W=R3.eexp(psi,m['H0'])-e0
    Efloor=-4+32*df
    Wmin=Efloor-e0
    # R4 pulse sweep input: compare each point with energy frontier lower bound.
    with open(Path(__file__).parent/'results/r4_scan.csv',newline='') as file:
        scan=list(csv.DictReader(file))
    scan_rows=[]
    for rec in scan:
        d=float(rec['doublon']); w=float(rec['absorbed_work'])
        floor=-4+32*d-e0
        if d<3/16 or d>5/16:floor=None # outside exact affine interval
        scan_rows.append({'amp':float(rec['amp']),'tau':float(rec['tau']),
                          'omega_ratio':float(rec['omega_ratio']),'D_final':d,'W_abs':w,
                          'sharp_cost':floor,
                          'sharp_fraction':(floor/w if floor is not None and w>0 else None),
                          'excess_above_sharp_bound':(w-floor if floor is not None else None)})
    assert all(r['excess_above_sharp_bound'] is None or r['excess_above_sharp_bound']>-3e-7 for r in scan_rows)
    assert abs(W-Wmin-(qfinal+4))<2e-9
    return ({'U':8,'L':4,'dim':m['dim'],'ground_energy':e0,'ground_D':d0,
             'pump_omega':omega,'pump_amplitude':.42,'pump_tau':.85,
             'final_D':df,'final_S_pi':sf,'final_kinetic':qfinal,
             'pumped_work':W,'exact_minimal_work_at_final_D':Wmin,
             'excess_over_minimum':W-Wmin,'excess_equals_kinetic_above_bottom':qfinal+4,
             'work_cost_fraction':Wmin/W,'target_D':.20,
             'exact_minimal_work_at_target_D':-4+32*.20-e0,
             'sharp_affine_interval':[3/16,5/16],
             'scan_count':len(scan_rows),'scan_on_exact_affine_interval':sum(r['sharp_cost'] is not None for r in scan_rows)},
            scan_rows)


def figure_frontier(out, info, rows):
    fig,ax=plt.subplots(figsize=(8.2,5.2))
    xs=np.linspace(3/16,5/16,301)
    ax.plot(xs,[-4+32*x-info['ground_energy'] for x in xs],label='Exact minimum work (symmetry-compatible)',lw=2.7,color='#003f5c')
    for tau,marker,color in [(.55,'o','#3274A1'),(.85,'s','#e07a3f'),(1.10,'^','#5b8b46')]:
        data=[r for r in rows if r['tau']==tau and r['omega_ratio']==1]
        ax.scatter([r['D_final'] for r in data],[r['W_abs'] for r in data],label=f'Gaussian, tau={tau:g}',s=42,marker=marker,color=color,alpha=.84)
    ax.scatter([info['final_D']],[info['pumped_work']],s=150,c='#b82020',marker='*',label='R2-R4 reference pulse',zorder=5)
    ax.plot([info['final_D']]*2,[info['exact_minimal_work_at_final_D'],info['pumped_work']],color='#b82020',lw=1.5,ls='--')
    ax.set(xlim=(.175,.328),ylim=(0,10),xlabel='Final doublon occupation per site',ylabel='Absorbed work / hopping energy',
           title='Exact minimum work at fixed doublon vs optical pumping')
    ax.grid(alpha=.18);ax.legend(fontsize=8,loc='upper left');fig.tight_layout()
    fig.savefig(out/'figure10_sharp_doublon_energy_frontier.png',dpi=190);plt.close(fig)


def figure_lie(out, cert):
    fig,ax=plt.subplots(figsize=(7.1,4.0))
    ax.step(np.arange(len(cert['rank_growth'])),cert['rank_growth'],where='post',color='#004b77',linewidth=2.1)
    ax.axhline(36,color='#c44a39',linestyle='--',linewidth=1.2,label=r'$\dim\mathfrak{u}(6)=36$')
    ax.set(xlabel='Accepted-commutator expansion step',ylabel='Exact rank over finite field',
           title='Symmetry-restricted dynamical Lie-algebra certificate',ylim=(0,39))
    ax.grid(alpha=.2);ax.legend();fig.tight_layout()
    fig.savefig(out/'figure11_modular_lie_rank.png',dpi=190);plt.close(fig)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=Path('results'))
    args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    q=build_integer_data();m=R2.ring_mats()
    assert q['dim']==6
    C=q['D_Tmin'];poly=sy.factor(C.charpoly().as_expr());
    assert sy.simplify(poly-(sy.Symbol('lambda')-sy.Rational(3,16))*(sy.Symbol('lambda')-sy.Rational(5,16)))==0
    tpoly=sy.factor(q['hc'].charpoly().as_expr());hpoly=sy.factor(q['h0'].charpoly().as_expr())
    full_charpoly=sy.factor((q['Hu']+q['Hc']).charpoly().as_expr())
    x=sy.Symbol('lambda')
    root_intervals=[]
    for factor,mult in sy.factor_list(full_charpoly)[1]:
        for (a,b),root_mult in sy.Poly(factor,x).intervals(eps=sy.Rational(1,10**12)):
            root_intervals.append({'factor':str(factor),'left':str(a),'right':str(b),
                                   'multiplicity':int(mult*root_mult),
                                   'left_float':float(a),'right_float':float(b)})
    root_intervals.sort(key=lambda row:row['left_float'])
    assert root_intervals[0]['right_float']<root_intervals[1]['left_float']
    assert 'lambda**3 - 24*lambda**2 + 112*lambda + 192'==root_intervals[0]['factor']
    assert root_intervals[0]['left_float']<=eigh(R2.ring_mats()['H0'])[0][0]<=root_intervals[0]['right_float']
    cert=mod_rank_certificate(q,1009)
    cert2=mod_rank_certificate(q,10007)
    assert cert['rank']==cert2['rank']==36
    info,rows=energy_frontier(q,m)
    assert abs(info['work_cost_fraction']-.8370177)<1e-6
    assert abs(info['ground_energy']+1.3202349582719)<1e-11
    assert abs(float(np.vdot(eigh(m['H0'])[1][:,0],m['D']@eigh(m['H0'])[1][:,0]).real)-info['ground_D'])<1e-12
    figure_frontier(args.out,info,rows)
    figure_lie(args.out,cert)
    with (args.out/'r5_pump_frontier.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    result={'schema':'R5 exact symmetry and energy frontier certificate','basis':'N_up=N_down=2, L=4; momentum pi; spin singlet',
        'symbolic':{'hilbert_dim':36,'invariant_sector_dim':q['dim'],'kinetic_ground_energy':-4,
                    'kinetic_ground_dim_in_sector':q['N'].cols,
                    'D_projected_exact_eigenvalues':['3/16','5/16'],
                    'D_projected_charpoly':str(poly),'T_reduced_charpoly':str(tpoly),
                    'H0_reduced_charpoly':str(hpoly),'H0_full_36x36_charpoly':str(full_charpoly),
                    'all_roots_exact_rational_isolation':root_intervals,'P_rank':int(q['P'].trace()),
                    'S2_integer_minpoly_certificate':True,'H(A)_sector_invariance':True,
                    'lie_algebra_mod1009':cert,'lie_algebra_mod10007':cert2},
        'energy_frontier':info,'interpretation':{'sharp_energy_cost':'infimum over all states in the symmetry sector with final D in [3/16,5/16]',
           'laser_achievability':'arbitrarily close under suitable smooth A(t), via dense Lie-generated control; not guaranteed by one Gaussian pulse',
           'not_a_bulk_transition':True,'not_interval_certified_numpy_eigenvalues':True}}
    with (args.out/'r5_verification.json').open('w') as f:json.dump(result,f,indent=2)
    print('R5 EXACT: sector dimension',q['dim'],'K0 kinetic min',-4,'P_D_P polynomial',poly)
    print('R5 EXACT: H0 reduced charpoly:',hpoly)
    print('R5 EXACT: H0 ground isolated interval',root_intervals[0]['left'],root_intervals[0]['right'])
    print('R5 EXACT: modular Lie ranks',cert['prime'],cert['rank'],cert2['prime'],cert2['rank'])
    print('R5 NUMERICAL: ',json.dumps(info,indent=2))
    print('R5 PASS all assertions')
if __name__=='__main__':main()
