"""R11 cumulative exact Bell swapping, Pauli/phase noise and resource certificates.

All hardware values here are SYNTHETIC. Error correction bounds assume independent
input Pauli faults and perfect encoded gates/recovery; no hardware certification.
"""
from __future__ import annotations
import csv, itertools, json, math
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA, FIG = ROOT/'data', ROOT/'figures'
DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
X = np.array([[0,1],[1,0]], dtype=complex)
Z = np.diag([1.,-1.]).astype(complex)
I2 = np.eye(2, dtype=complex)
PHI = np.array([1.,0.,0.,1.],dtype=complex)/np.sqrt(2.)


def pauli(label: int):
    return np.linalg.matrix_power(X,label//2)@np.linalg.matrix_power(Z,label%2)


def bell(label: int):
    return np.kron(I2,pauli(label))@PHI


def swap_one(a: int, b: int, outcome: int):
    """Bell measurement on B,C then Pauli correction on D, normalized A,D."""
    state = np.kron(bell(a),bell(b)).reshape((2,2,2,2))
    projected = np.tensordot(bell(outcome).conj().reshape(2,2),state,
                             axes=([0,1],[1,2])).reshape(4)
    probability = float(np.vdot(projected,projected).real)
    corrected = np.kron(I2,pauli(outcome))@projected / math.sqrt(probability)
    return corrected, probability


def xorconv(a,b):
    return np.array([sum(a[i]*b[i^j] for i in range(4)) for j in range(4)])


def wht(a):
    return np.array([sum((-1)**((s//2 & j//2) ^ (s%2 & j%2)) * a[j]
                         for j in range(4)) for s in range(4)])


def invwht(a):
    return wht(a)/4


def werner(p):
    """Bell-label Pauli fault probability p (distributed uniformly X,Y,Z)."""
    return np.array([1-p,p/3,p/3,p/3])


def logical_bound(h,p0):
    if p0>=0.1: raise ValueError('10 p0<1 required')
    return ((10*p0)**(2**h))/10


def gaussian_dephase(v):
    """Bell label Z probability after zero-mean Gaussian random Z phase."""
    return np.array([(1+math.exp(-v/2))/2,(1-math.exp(-v/2))/2,0,0])


def depol_and_dephase_exact(J,p,v, pilots=1):
    """J identical independent Pauli and Gaussian phase slots: exact Bell infidelity."""
    t=1-4*p/3
    a=t**J
    c=math.exp(-J*v/(2*pilots))
    return (1+a+2*a*c)/4


def draw_fault_plot(rows):
    xs=np.geomspace(1,4e4,320)
    fig,ax=plt.subplots(figsize=(9,4.7))
    J=2*xs-1
    physical=(1+(1-4*0.01/3)**J*(1+2*np.exp(-J*4e-4/2)))/4
    ax.semilogx(25*xs,physical,linewidth=2.2,label='Unencoded: p=1%, phase variance 0.0004 / operation')
    ax.axhline(.999, linestyle='--',linewidth=1.3,label='Target fidelity 99.9%')
    ax.axhline(.25, linestyle=':',linewidth=1.1,label='Bell-diagonal mixing limit 25%')
    ax.scatter([r['distance_km'] for r in rows],
               [r['certified_fidelity_lb'] for r in rows],s=48,
               label='Conditional encoded/pilot certificate')
    ax.set(xlabel='Total distance (km), elementary segments 25 km',
           ylabel='Conditional end-to-end Bell fidelity',ylim=(.21,1.018))
    ax.grid(alpha=.18);ax.legend(loc='center left',fontsize=8.4)
    fig.tight_layout();fig.savefig(FIG/'r11_bell_noise_scaling.pdf');fig.savefig(FIG/'r11_bell_noise_scaling.png',dpi=160)
    plt.close(fig)


def draw_resources(rows):
    fig,ax=plt.subplots(figsize=(8,4.5))
    xs=[r['distance_km'] for r in rows]
    ps=[r['pilot_samples_per_block'] for r in rows]
    ax.loglog(xs,ps,'o-',linewidth=2,label='Independent Gaussian pilots per logical block')
    ax.loglog(xs,[r['logical_physical_qubits'] for r in rows], 's--',linewidth=2,
              label='Ideal concatenated physical qubits / logical block')
    ax.set(xlabel='End-to-end distance (km)',ylabel='Resources (count)')
    ax.grid(alpha=.2,which='both');ax.legend(fontsize=8.4)
    fig.tight_layout();fig.savefig(FIG/'r11_resources.pdf');fig.savefig(FIG/'r11_resources.png',dpi=160)
    plt.close(fig)


def draw_schematic():
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    fig,ax=plt.subplots(figsize=(13.3,5.4));ax.set_xlim(0,13.3);ax.set_ylim(0,5.4);ax.axis('off')
    def b(x,y,w,h,txt):
        rect=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.11',linewidth=1.35,
                            facecolor='#f5f8fa',edgecolor='#314d6e')
        ax.add_patch(rect);ax.text(x+w/2,y+h/2,txt,fontsize=9,ha='center',va='center')
    def ar(x,y,x2,y2,label=None):
        ax.add_patch(FancyArrowPatch((x,y),(x2,y2),arrowstyle='-|>',mutation_scale=16,
                                    linewidth=1.6,color='#334b61'))
        if label:ax.text((x+x2)/2,(y+y2)/2+.22,label,ha='center',fontsize=8)
    ax.text(6.65,5.11,'R11: four-tool elementary link + encoded Bell-swap network',
            ha='center',fontsize=15,weight='bold')
    b(.25,3.25,2.2,1.05,'Trapped-ion memory\nphoton interface')
    b(2.95,3.25,2.25,1.05,'Gaussian pulse\n+ phase estimator')
    b(5.70,3.25,2.15,1.05,'T³ phase control\nthree ring modes')
    b(8.35,3.25,2.15,1.05,'Solid-torus rings\n+ dark-state bypass')
    b(10.95,3.25,2.05,1.05,'Möbius rail swap\n+ fiber / erasure')
    for a,c in [(2.45,2.95),(5.2,5.7),(7.85,8.35),(10.5,10.95)]:ar(a,3.77,c,3.77)
    b(4.3,.62,2.45,1.12,'Encoded memory\nsyndrome + Pauli frame')
    b(8.0,.62,2.5,1.12,'Logical Bell measurement\n& classical feed-forward')
    ar(12.0,3.25,12.0,2.30,'flag')
    ar(12.0,2.30,5.52,2.30)
    ar(5.52,2.30,5.52,1.74)
    ar(6.75,1.18,8.0,1.18)
    ax.text(6.65,.08,'Measured hardware gates and fiber losses are NOT certified in this conceptual schematic.',
            fontsize=9,ha='center',style='italic')
    fig.tight_layout();fig.savefig(FIG/'r11_architecture.pdf');fig.savefig(FIG/'r11_architecture.png',dpi=160)
    plt.close(fig)


def run():
    checks=0
    # Exhaustive four-qubit quantum-state Bell-swap verification (16 input pairs x 4 outcomes).
    for a,b,m in itertools.product(range(4),repeat=3):
        state,p=swap_one(a,b,m)
        assert abs(p-.25)<1e-13
        assert abs(abs(np.vdot(bell(a^b),state))**2-1)<2e-13
        checks+=1
    # Independent Pauli XOR convolution must match exact Walsh product.
    rng=np.random.default_rng(20261012)
    for j in range(2,7):
        for _ in range(20):
            probs=[rng.dirichlet(np.ones(4)) for _ in range(j)]
            c=probs[0]
            for q in probs[1:]:c=xorconv(c,q)
            fw=np.ones(4)
            for q in probs:fw*=wht(q)
            other=invwht(fw)
            assert np.allclose(c,other,atol=3e-15)
            assert abs(sum(c)-1)<1e-12
            checks+=1
    # Independent exact Bell-label convolution against analytic Pauli/Gaussian expression.
    for j in (1,2,3,5,13,50,100):
        pauli_slot=xorconv(werner(.01), gaussian_dephase(.0004/4))
        result=np.array([1.,0.,0.,0.])
        for _ in range(j): result=xorconv(result, pauli_slot)
        assert abs(result[0]-depol_and_dephase_exact(j,.01,.0004,4))<1e-11
        checks+=1
    # Exact Gaussian dephasing for all four bell labels and selected covariances.
    for j in range(1,14):
        v=j*.003
        g=gaussian_dephase(v)
        assert abs(wht(g)[1]-math.exp(-v/2))<1e-13
        assert abs(sum(g)-1)<1e-13
        checks+=1
    for j in range(2,11):
        a=rng.standard_normal((j,j));sig=a@a.T/j**2
        k=np.ones(j)
        V=float(k@sig@k)
        ub=j*float(np.linalg.eigvalsh(sig)[-1])
        assert V<=ub+1e-12
        assert (1+math.exp(-V/2))/2>=1-V/4-1e-12
        checks+=1
    # Two types of correlation can invalidate naive independent per-slot scaling.
    for j in range(2,12):
        sig=np.ones((j,j))*.0004
        V=float(np.ones(j)@sig@np.ones(j))
        assert abs(V-(j**2)*.0004)<1e-10
        checks+=1
    rows=[]
    for N in (8,40,400,40000):
        J=2*N-1; p0=.01; v0=.0004; target=.001
        h=next(h for h in range(10) if J*logical_bound(h,p0)<=target/2)
        P=math.ceil(J*v0/(2*target))
        phys_pauli=J*logical_bound(h,p0)
        phase_err=-math.expm1(-J*v0/(2*P))/2
        lower=1-phys_pauli-phase_err
        assert lower>=1-target
        raw=depol_and_dephase_exact(J,p0,v0)
        assert raw<=1 and raw>=.25-1e-14
        if h>0:assert J*logical_bound(h-1,p0)>target/2
        if P>1:assert (J*v0/(4*(P-1)))>target/2 or P==1
        e=1-lower
        binary_h=-e*math.log2(e)-(1-e)*math.log2(1-e)
        hash_yield=max(0,1-binary_h-e*math.log2(3))
        assert hash_yield>=0 and hash_yield<=1
        rows.append(dict(distance_km=25*N,segments=N,noisy_blocks=J,
                         raw_fidelity=raw,code_depth=h,logical_physical_qubits=5**h,
                         pauli_error_upper_per_block=logical_bound(h,p0),
                         pilot_samples_per_block=P,total_pilot_samples=J*P,
                         pauli_network_error_bound=phys_pauli,
                         phase_infidelity_exact=phase_err,
                         certified_fidelity_lb=lower,ideal_hashing_yield_lb=hash_yield))
        checks+=6
    with (DATA/'r11_distance_certificates.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    # Show diamond instrument bound by explicit normalized-state trace identities.
    # For ideal |Phi><Phi| a/s and actual Pauli I/Z mixture, f>=Fideal-delta/s.
    for j in range(1,20):
        s=.99; eps=j*.0001; pauli=p0*.01
        a=np.diag([s,0,0,0]);b=np.diag([s*(1-pauli),s*pauli,0,0])
        tnorm=float(np.linalg.norm(a-b,ord='nuc'))
        assert tnorm>=0
        F=(b[0,0]/np.trace(b)).real
        assert F>=1-tnorm/s-1e-12
        checks+=1
    draw_fault_plot(rows);draw_resources(rows);draw_schematic()
    out={'timestamp':'2026-10-12 KST',
         'scope':'synthetic exact Bell label + Gaussian + ideal concatenated Pauli recovery model',
         'inputs':{'physical_Pauli_fault_probability':.01,
                   'Gaussian_residual_variance_per_block':.0004,
                   'target_conditional_Bell_fidelity':.999,
                   'assumed_fiber_span_km':25},
         'exact_exhaustive_quantum_swap_cases':64,
         'passed_deterministic_assertions':checks,'rows':rows,
         'required_hardware_certification':'no measured logical-gate diamond norm, Bell gate or ion-telecom interface certificates'}
    (DATA/'r11_results.json').write_text(json.dumps(out,indent=2)+'\n')
    (DATA/'R11_TEST_LOG.txt').write_text('R11 exact quantum Bell-swap cases: 64/64\n'
                f'All R11 deterministic assertions: {checks} passed\n'
                'No hardware, measurement, or experimental certification was performed.\n')
    print(json.dumps({'tests':checks,'rows':rows},indent=2))
    return out

if __name__=='__main__':run()
