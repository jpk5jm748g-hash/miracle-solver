#!/usr/bin/env python3
"""Independent reproducibility checks of the explicit propagation manuscript.
Python >=3.10; numpy, scipy, matplotlib. All calculations deterministic.
The tests compare exact finite linear algebra with Bessel image sums and exact
Lindblad matrix evolution; plot values are independently generated from formulas.
"""
import csv, json, math
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.special import jv, airy, zeta
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / 'figures'
RES = ROOT / 'results'
FIG.mkdir(exist_ok=True); RES.mkdir(exist_ok=True)


def rate(n, t, J=1.0):
    """Legendre rate for Bessel envelope, n>=0, t>=0."""
    n = np.asarray(n, dtype=float)
    z = 2.0 * abs(J) * t
    if z == 0:
        return np.where(n == 0, 0.0, np.inf)
    ratio = np.maximum(n/z, 1.0)
    out = np.where(n > z, n*np.arccosh(ratio)-np.sqrt(np.maximum(n*n-z*z,0.0)), 0.0)
    return out


def twisted_hamiltonian(L, J=1.0):
    """2-fiber twisted cycle: one wrap swaps the two fibers."""
    H = np.zeros((2*L, 2*L), dtype=complex)
    idx = lambda x,a: 2*x+a
    for x in range(L):
        for a in range(2):
            nx, na = ((x+1,a) if x < L-1 else (0,1-a))
            i, j = idx(x,a),idx(nx,na)
            H[i,j] += J
            H[j,i] += J
    return H


def image_kernel(L, t, x, a, y, b, J=1.0, wmax=24):
    d = x-y
    v = 0.0j
    for w in range(-wmax, wmax+1):
        if ((a^b) == (w % 2)):
            n = d+w*L
            v += np.exp(-0.5j*np.pi*n) * jv(n,2*J*t)
    return v


def test_twist():
    errors = []
    for L in (7, 10, 13):
        H = twisted_hamiltonian(L)
        for t in (0.6, 2.7, 7.3):
            U = expm(-1j*H*t)
            diffs=[]
            for x in range(L):
                for a in (0,1):
                    for y in (0, min(2,L-1)):
                        for b in (0,1):
                            diffs.append(abs(U[2*x+a,2*y+b]-image_kernel(L,t,x,a,y,b)))
            errors.append(max(diffs))
    result=max(errors)
    assert result < 2e-12, f'Twisted image sum mismatch: {result}'
    return result


def test_three_torus():
    lengths=[7,8,9]
    hops=[1.,0.7,1.2]
    disp=[2,3,-1]
    t=2.37
    product=1+0j
    for L,J,d in zip(lengths,hops,disp):
        modes=2*np.pi*np.arange(L)/L
        direct=np.mean(np.exp(1j*modes*d-1j*2*J*t*np.cos(modes)))
        images=sum(np.exp(-.5j*np.pi*(d+w*L))*jv(d+w*L,2*J*t) for w in range(-16,17))
        assert abs(direct-images)<3e-14
        product *= direct
    return abs(product)


def test_bessel():
    ns=np.arange(0,131)
    t=29.
    real=np.abs(jv(ns,2*t))
    envelope=np.exp(-rate(ns,t))
    max_violation=float(np.max(real-envelope))
    assert max_violation < 5e-14, f'Bessel Chernoff inequality violated {max_violation}'
    airy0=airy(0)[0]
    c=(2**(1/3))*airy0
    rows=[]
    for n in (30,60,120,240,480,960):
        sample=float(jv(n,n))
        scaled=n**(1/3)*sample
        rows.append({'distance':n,'front_amplitude':sample,'n13_times_amplitude':scaled,
                     'airy_limit':c,'relative_error':abs(scaled/c-1)})
    with open(RES/'bessel_front.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)

    fig,ax=plt.subplots(figsize=(6.7,3.45))
    ax.plot(ns, np.maximum(real,1e-18),lw=1.7,label=r'Exact $|J_n(2Jt)|$')
    ax.plot(ns, np.maximum(envelope,1e-18),'--',lw=2,label='Certified Chernoff envelope')
    ax.axvline(2*t,ls=':',lw=1.8,color='gray',label=r'$n=2Jt$')
    ax.set(yscale='log',ylim=(1e-18,1.5),xlim=(0,130),xlabel='Separation $n$ (lattice spacings)',
           ylabel='Single-excitation amplitude',title=r'Exact tail and sharp ballistic front ($J=1,\ t=29$)')
    ax.legend(fontsize=8,loc='lower left');ax.grid(alpha=.22);fig.tight_layout()
    fig.savefig(FIG/'sharp_front.pdf');fig.savefig(FIG/'sharp_front.png',dpi=180);plt.close(fig)
    return max_violation,rows,c


def bump(q):
    q=np.asarray(q)
    res=np.zeros_like(q,dtype=float)
    good=np.abs(q)<1
    res[good]=np.exp(-1/(1-q[good]**2))
    return res


def packet_fidelity(distance, N=32768, J=1.0):
    """Fourier-bandlimited packet, truncated at a sender window and sent to
    the translated receiver window, on a ring much longer than travel distance.
    This uses exact FFT propagation, not a numerical PDE integrator.
    """
    w=float(distance**.45)
    R=int(np.ceil(distance**.74))
    assert 2*R < distance and distance+2*R < N//2
    k=2*np.pi*np.fft.fftfreq(N)
    k0=-np.pi/2
    q=(k-k0+np.pi)%(2*np.pi)-np.pi
    hat=bump(w*q)
    hat=hat/np.linalg.norm(hat)
    psi=np.fft.ifft(hat)*np.sqrt(N)
    sidx=np.arange(N)
    signed=np.where(sidx<=N//2,sidx,sidx-N)
    mask=(np.abs(signed)<=R)
    input_state=np.where(mask,psi,0.0)
    delta=np.linalg.norm(psi-input_state)
    input_state/=np.linalg.norm(input_state)
    output_target=np.roll(input_state,distance)
    t=distance/(2*J)
    Upsi=np.fft.ifft(np.fft.fft(input_state)*np.exp(-1j*(2*J*np.cos(k))*t))
    f=np.vdot(output_target,Upsi)
    eps=J*t/(3*w**3)
    analytic_bound=max(0.0, 1.0-eps-2*np.sqrt(2)*delta)**2
    fid=abs(f)**2
    assert fid+5e-12>=analytic_bound, (distance,fid,analytic_bound)
    return {'distance':distance,'time':t,'spectral_width_parameter':w,
            'sender_halfwidth':R,'truncation_norm':float(delta),
            'dispersion_error_certificate':eps,'certified_fidelity_lower':analytic_bound,
            'exact_fidelity':fid}


def test_packet():
    rows=[packet_fidelity(d) for d in (512,1024,2048,4096)]
    assert rows[-1]['exact_fidelity'] > .95
    with open(RES/'packet_transfer.csv','w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
    fig,ax=plt.subplots(figsize=(6.4,3.35))
    ds=[r['distance'] for r in rows]
    ax.plot(ds,[r['exact_fidelity'] for r in rows],'o-',label='Exact FFT mode-to-mode fidelity',lw=2)
    ax.plot(ds,[r['certified_fidelity_lower'] for r in rows],'s--',label='Rigorous finite-window lower bound',lw=1.8)
    ax.set(xlabel='Propagation distance $L$',ylabel='Noiseless channel transmissivity $|f|^2$',ylim=(-.02,1.04),
           title=r'Constructive transmission at the exact speed $v_*=2J$')
    ax.grid(alpha=.22);ax.legend(fontsize=8,loc='lower right');fig.tight_layout()
    fig.savefig(FIG/'achievable_transfer.pdf');fig.savefig(FIG/'achievable_transfer.png',dpi=180);plt.close(fig)
    return rows


def lindblad_super(H, jumps):
    """vec in Fortran column-major convention, d rho/dt = L vec(rho)."""
    d=H.shape[0];eye=np.eye(d,dtype=complex)
    L=-1j*(np.kron(eye,H)-np.kron(H.T,eye))
    for A in jumps:
        ADA=A.conj().T@A
        L+= np.kron(A.conj(),A)-.5*np.kron(eye,ADA)-.5*np.kron(ADA.T,eye)
    return L


def test_open_lindblad():
    n=6; d=n+1
    kappa=.08;gamma=.035;t=2.3
    H=np.zeros((d,d),dtype=complex)
    for j in range(n-1):
        H[j+1,j+2]=1.;H[j+2,j+1]=1.
    jumps=[]
    for j in range(n):
        L=np.zeros((d,d),dtype=complex);L[0,j+1]=np.sqrt(kappa);jumps.append(L)
        Z=np.zeros((d,d),dtype=complex);Z[j+1,j+1]=np.sqrt(gamma);jumps.append(Z)
    LL=lindblad_super(H,jumps)
    rho0=np.zeros((d,d),dtype=complex)
    rho0[0,0]=rho0[1,1]=rho0[0,1]=rho0[1,0]=.5
    rho_t=(expm(t*LL)@rho0.reshape(-1,order='F')).reshape(d,d,order='F')
    U=expm(-1j*H[1:,1:]*t)
    # vacuum--excitation element evolves with exp(-(kappa+gamma)t/2)
    pred=.5*np.exp(-.5*(kappa+gamma)*t)*np.conj(U[:,0])
    coher=np.max(np.abs(rho_t[0,1:]-pred))
    exc_trace=np.trace(rho_t[1:,1:]).real
    predicted_exc_trace=.5*np.exp(-kappa*t)
    assert coher <2e-12
    assert abs(exc_trace-predicted_exc_trace)<2e-12
    assert abs(np.trace(rho_t)-1)<2e-12
    assert np.linalg.eigvalsh(rho_t).min() >-2e-13
    # Trace-distance Duhamel for single-excitation normalized state
    rhoexc0=np.zeros((n,n),complex);rhoexc0[0,0]=1
    # no gamma propagator
    pure=U@rhoexc0@U.conj().T
    rhoexc=rho_t[1:,1:]/(.5*np.exp(-kappa*t))
    trace_distance=np.sum(np.abs(np.linalg.eigvalsh(rhoexc-pure)))
    assert trace_distance <=min(2,2*gamma*t)+5e-13
    return {'coherence_error':float(coher),'excitation_trace_error':float(abs(exc_trace-predicted_exc_trace)),
            'gaussian_dephasing_trace_norm_deviation':float(trace_distance),
            'duhamel_bound':2*gamma*t}


def h2(x):
    if x<=0 or x>=1: return 0.0
    return -x*np.log2(x)-(1-x)*np.log2(1-x)


def qcapacity(eta):
    if eta<=.5: return 0.0
    z=minimize_scalar(lambda p: -(h2(eta*p)-h2((1-eta)*p)),
                      method='bounded',bounds=(0,1),options={'xatol':1e-13})
    return max(0.,-float(z.fun))


def test_capacity():
    assert qcapacity(.5)==0
    assert abs(qcapacity(1.)-1.)<1e-11
    kappas=[0.,.01,.035]
    distances=np.arange(1,201,2)
    fig,ax=plt.subplots(figsize=(6.6,3.35))
    for kappa in kappas:
        caps=np.array([qcapacity(np.exp(-kappa*d/2)) for d in distances])
        ax.plot(distances,caps,label=rf'$\kappa={kappa:g}$')
    ax.set(xlabel='Distance $L$; ideal arrival time $T=L/(2J)$',
           ylabel='One-use asymptotic quantum capacity (qubits/use)',
           title='Upper envelope from uniform excitation loss ($J=1$)',ylim=(0,1.02))
    ax.legend(fontsize=9);ax.grid(alpha=.2);fig.tight_layout()
    fig.savefig(FIG/'loss_capacity_envelope.pdf');fig.savefig(FIG/'loss_capacity_envelope.png',dpi=180);plt.close(fig)
    return {'threshold_times':{str(k): ('infinite' if k==0 else math.log(2)/k) for k in kappas}}


def test_interacting_only():
    """Guard against conflating diagonal interactions with disconnected sites.
    U n_0 n_1 transports phase information but does not move excitation.
    """
    eye=np.eye(2, dtype=complex)
    n=np.diag([0.,1.]).astype(complex)
    sx=np.array([[0,1],[1,0]],complex)
    H=np.kron(n,n)
    A=np.kron(sx,eye)
    B=np.kron(eye,sx)
    U=expm(-.7j*H)
    phase_comm=np.linalg.norm((U.conj().T@A@U)@B-B@(U.conj().T@A@U),ord=2)
    assert phase_comm > .1, phase_comm
    # Exact free disconnected onsite Hamiltonian cannot propagate any info.
    H0=.7*np.kron(n,eye)+.9*np.kron(eye,n)
    U0=expm(-1j*H0)
    comm0=np.linalg.norm((U0.conj().T@A@U0)@B-B@(U0.conj().T@A@U0),ord=2)
    assert comm0 <1e-13
    return {'phase_only_two_site_commutator':float(phase_comm),
            'fully_decoupled_commutator':float(comm0)}


def plot_speed_comparison():
    # Each value is the exact componentwise or Euclidean group-velocity maximum.
    names=['1D chain', 'Z2-twisted ring', '3D: x axis', '3D: y axis',
           '3D: z axis', '3D: Euclidean norm']
    vals=[2.,2.,2.,1.4,2.4,2*np.sqrt(1+0.7**2+1.2**2)]
    fig, ax = plt.subplots(figsize=(6.8,3.3))
    yy=np.arange(len(names))
    ax.barh(yy,vals,alpha=.85)
    ax.set_yticks(yy,names,fontsize=8.4)
    ax.invert_yaxis()
    for y,v in zip(yy,vals):ax.text(v+.05,y,f'{v:.3f}',va='center',fontsize=8)
    ax.set(xlim=(0,4.2),xlabel=r'Sharp kinematic speed, lattice spacings per $1/J_x$',
           title=r'Exact speed comparison; $J_x=1,\ J_y=0.7,\ J_z=1.2$')
    ax.grid(axis='x',alpha=.18)
    fig.tight_layout();fig.savefig(FIG/'speed_comparison.pdf')
    fig.savefig(FIG/'speed_comparison.png',dpi=180);plt.close(fig)
    return dict(zip(names,vals))


def main():
    speeds=plot_speed_comparison()
    interacting=test_interacting_only()
    tw=test_twist()
    three=test_three_torus()
    viol,front,c=test_bessel()
    packet=test_packet()
    openres=test_open_lindblad()
    cap=test_capacity()
    S5=4*zeta(3)-8*zeta(4)+6*zeta(5)-1
    summary={'settings':{'hbar':1,'nearest_neighbor_J':1,'time_unit':'inverse J'},
             'twisted_cycle_max_abs_error':tw,'three_torus_sample_kernel_magnitude':three,
             'bessel_chernoff_max_violation':viol,'front_airy_constant':c,
             'wavepacket':packet,'gaussian_lindblad':openres,
             'F5_l1_sum_3d':float(S5),'F5_convolution_upper':float(32*S5),
             'amplitude_damping_capacity':cap,'interaction_vs_decoupled':interacting,'exact_speed_comparison':speeds,'test_status':'PASS'}
    with open(RES/'verified_results.json','w') as f:json.dump(summary,f,indent=2,allow_nan=False)
    print(json.dumps(summary,indent=2,allow_nan=False))

if __name__=='__main__':main()
