#!/usr/bin/env python3
"""Exact and reproducible checks for a monitored graph-state entanglement-percolation model.

All random outcomes follow Born probabilities. The finite enumeration involves no sampling.
For topology, a triangular strip is quotiented by translation (cylinder) or glide
reflection (Mobius): (i,j)->(i+L+j,-j), in triangular lattice coordinates.
"""
from __future__ import annotations
import argparse, csv, json, math
from collections import deque
from pathlib import Path
import numpy as np

DIRECTIONS = ((1,0),(0,1),(1,-1),(-1,0),(0,-1),(-1,1))

def triangular_patch(nx:int,ny:int):
    vs=[(i,j) for i in range(nx) for j in range(ny)]
    return create_graph(vs)

def create_graph(vs):
    vs=list(vs); idx={v:k for k,v in enumerate(vs)}
    edges=set()
    for v in vs:
        for di,dj in DIRECTIONS:
            w=(v[0]+di,v[1]+dj)
            if w in idx and idx[v]!=idx[w]:
                edges.add(tuple(sorted((idx[v],idx[w]))))
    return vs, sorted(edges)

def twisted_strip(L:int,H:int, mobius:bool):
    assert L>=4 and H>=1
    vs=[(i,j) for j in range(-H,H+1) for i in range(-H,L+H+1)
        if 0 <= i+j/2 < L]
    assert len(vs)==L*(2*H+1), (L,H,len(vs))
    idx={v:k for k,v in enumerate(vs)}
    def canonical(v):
        i,j=v
        x=i+j/2
        k=math.floor(x/L)
        newx=x-k*L
        newj=((-1)**k)*j if mobius else j
        newi=int(round(newx-newj/2))
        return newi,newj
    edges=set()
    for v in vs:
        for di,dj in DIRECTIONS:
            w=(v[0]+di,v[1]+dj)
            if abs(w[1])>H: continue
            wc=canonical(w)
            assert wc in idx, (v,w,wc)
            if wc!=v: edges.add(tuple(sorted((idx[v],idx[wc]))))
    return vs, sorted(edges)

def adjacency(n,edges):
    adj=[[] for _ in range(n)]
    for a,b in edges:
        adj[a].append(b); adj[b].append(a)
    return adj

def path_BFS(adj, a,b,open_set):
    if a not in open_set or b not in open_set:return None
    queue=deque([a]); parents={a:-1}
    while queue:
        x=queue.popleft()
        if x==b:
            ans=[]
            while x!=-1:
                ans.append(x); x=parents[x]
            return ans[::-1]
        for y in adj[x]:
            if y in open_set and y not in parents:
                parents[y]=x; queue.append(y)
    return None

def enumeration(n,edges,a,b):
    adj=adjacency(n,edges)
    internal=[i for i in range(n) if i not in (a,b)]
    counts=[0]*(len(internal)+1)
    branches=[]
    for mask in range(1<<len(internal)):
        opens={a,b}|{i for k,i in enumerate(internal) if (mask>>k)&1}
        path=path_BFS(adj,a,b,opens)
        if path is not None: counts[mask.bit_count()]+=1
        branches.append((opens,path))
    return counts,branches

def poly_prob(counts,q):
    m=len(counts)-1
    return sum(c*(q**k)*((1-q)**(m-k)) for k,c in enumerate(counts))

def graph_state(n,edges):
    z=np.arange(1<<n, dtype=np.uint64)
    parity=np.zeros(len(z),dtype=np.uint8)
    for i,j in edges:
        parity^=(((z>>np.uint64(i))&1) & ((z>>np.uint64(j))&1)).astype(np.uint8)
    # Index bit i corresponds to tensor axis n-1-i.
    return np.where(parity==0,1.,-1.).astype(np.complex128)/math.sqrt(1<<n)

def projected_pair(n,edges,a,b,path):
    assert a!=b
    state=graph_state(n,edges).reshape((2,)*n)
    remaining=list(range(n-1,-1,-1))
    intern=set(path[1:-1]) if path else set()
    for j in range(n-1,-1,-1):
        if j in (a,b): continue
        axis=remaining.index(j)
        bra=(np.array([1.,1.])/math.sqrt(2)) if j in intern else np.array([1.,0.])
        state=np.tensordot(bra,state,axes=([0],[axis]))
        remaining.pop(axis)
    arr=np.asarray(state).reshape(2,2)
    norm=np.linalg.norm(arr)
    if norm<1.e-13:
        raise ArithmeticError('zero-probability outcome')
    s=np.linalg.svd(arr/norm,compute_uv=False)**2
    s=s[s>1.e-13]
    entropy=-float(np.sum(s*np.log(s)))
    return entropy, norm**2

def graph_entropy_rank(n,edges,open_set,subset_a):
    A=sorted(set(subset_a)&open_set)
    B=sorted(open_set-set(A))
    mat=[[1 if tuple(sorted((a,b))) in set(edges) else 0 for b in B] for a in A]
    # GF(2) Gaussian elimination
    piv=0
    for c in range(len(B)):
        row=next((r for r in range(piv,len(A)) if mat[r][c]),None)
        if row is None:continue
        mat[piv],mat[row]=mat[row],mat[piv]
        for r in range(len(A)):
            if r!=piv and mat[r][c]:
                mat[r]=[u^v for u,v in zip(mat[r],mat[piv])]
        piv+=1
        if piv==len(A):break
    return piv*math.log(2)

def independent_graph_entropy(n,edges,open_set,subset_a):
    nodes=sorted(open_set); local_index={v:k for k,v in enumerate(nodes)}
    state=graph_state(len(nodes),[(local_index[i],local_index[j]) for i,j in edges if i in open_set and j in open_set])
    # indexed with little-endian bit positions: bipartition via transpose for Schmidt SVD
    A=[local_index[v] for v in sorted(subset_a & open_set)]
    B=[i for i in range(len(nodes)) if i not in A]
    mat=state.reshape((2,)*len(nodes)).transpose(
        [len(nodes)-1-i for i in A+B]).reshape(1<<len(A),1<<len(B))
    ss=np.linalg.svd(mat,compute_uv=False)**2
    ss=ss[ss>1.e-13]
    return -float(np.sum(ss*np.log(ss)))

def all_outcomes_quantum(n, edges, a, b, branches):
    """For each survival pattern, verify every nonzero Born outcome, no postselection."""
    H = np.array([[1.,1.],[1.,-1.]]) / math.sqrt(2)
    full = graph_state(n,edges).reshape((2,)*n)
    measured=[i for i in range(n) if i not in (a,b)]
    perm=[n-1-i for i in measured] + [n-1-a,n-1-b]
    max_conc_err=0.;max_prob_err=0.;nonzero=0;patterns=0
    for opens,path in branches:
        state=full.copy()
        intern=set(path[1:-1]) if path is not None else set()
        for j in intern:
            axis=n-1-j
            state=np.moveaxis(np.tensordot(H,state,axes=([1],[axis])),0,axis)
        mat=state.transpose(perm).reshape(1<<(n-2),4)
        norms=np.sum(abs(mat)**2,axis=1)
        max_prob_err=max(max_prob_err,abs(float(norms.sum())-1))
        for row,norm2 in zip(mat,norms):
            if norm2 < 1.e-12: continue
            A=row.reshape((2,2))
            concurrence=2*abs(np.linalg.det(A))/norm2
            expected=1. if path is not None else 0.
            max_conc_err=max(max_conc_err,abs(concurrence-expected))
            nonzero+=1
        patterns+=1
    return {'patterns_exhausted':patterns,'nonzero_born_outcomes_checked':nonzero,
            'max_concurrence_error':max_conc_err,
            'max_total_born_probability_error':max_prob_err}

def exact_certificate(outdir:Path):
    vs,edges=triangular_patch(3,3)
    a=vs.index((0,1)); b=vs.index((2,1)); n=len(vs)
    counts,branches=enumeration(n,edges,a,b)
    maxerr=0.; maxrankerr=0.; normerr=0.
    for opens,path in branches:
        entropy,branchweight=projected_pair(n,edges,a,b,path)
        wanted=math.log(2) if path is not None else 0.
        maxerr=max(maxerr,abs(entropy-wanted))
        if branchweight<=0:raise ArithmeticError('branch weight zero')
        A={v for v in opens if vs[v][0]<=1}
        independent=independent_graph_entropy(n,edges,opens,A)
        rankformula=graph_entropy_rank(n,edges,opens,A)
        maxrankerr=max(maxrankerr,abs(independent-rankformula))
    normerr=max(abs(sum(math.comb(n-2,k)*q**k*(1-q)**(n-2-k) for k in range(n-1))-1)
                for q in [0,0.13,0.5,0.83,1.])
    if maxerr>1.e-10 or maxrankerr>1.e-10 or normerr>1.e-12:
        raise AssertionError((maxerr,maxrankerr,normerr))
    rows=[{'q_survival':f'{q:.6f}','p_measurement':f'{1-q:.6f}',
           'P_entanglement_exact':f'{poly_prob(counts,q):.12f}',
           'mean_entropy_nat':f'{poly_prob(counts,q)*math.log(2):.12f}'}
          for q in [0.,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.]]
    with (outdir/'finite_exact.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader();writer.writerows(rows)
    exhaustive=all_outcomes_quantum(n,edges,a,b,branches)
    assert exhaustive['max_concurrence_error']<1.e-10
    assert exhaustive['max_total_born_probability_error']<1.e-12
    return {'vertices':n,'edges':len(edges),'terminals':[vs[a],vs[b]],
            'all_outcomes':exhaustive,
            'success_counts_by_number_of_surviving_internal_sites':counts,
            'exact_success_at_q_half_numerator':sum(counts),
            'exact_success_at_q_half_denominator':2**(n-2),
            'quantum_branch_max_entropy_error':maxerr,
            'independent_schmidt_vs_GF2_max_error':maxrankerr,
            'born_instrument_norm_max_error':normerr,
            'all_128_internal_patterns_verified':len(branches)==128}

def mobius_certificate(outdir):
    L,H=4,1
    v0,e0=twisted_strip(L,H,False)
    v1,e1=twisted_strip(L,H,True)
    assert v0==v1
    scores=[]
    for a in range(len(v0)):
        for b in range(a+1,len(v0)):
            if (a,b) in e0 or (a,b) in e1: continue  # exclude direct-neighbor effects
            c0,_=enumeration(len(v0),e0,a,b)
            c1,_=enumeration(len(v0),e1,a,b)
            delta=sum(c1)-sum(c0)
            scores.append((abs(delta),delta,a,b,c0,c1))
    best=max(scores)
    _,delta,a,b,c0,c1=best
    with (outdir/'mobius_vs_cylinder.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['p_measurement','cylinder_P','mobius_P','difference'])
        for p in [0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1]:
            q=1-p; vcy=poly_prob(c0,q);vmo=poly_prob(c1,q)
            wr.writerow([f'{p:.6f}',f'{vcy:.12f}',f'{vmo:.12f}',f'{vmo-vcy:.12f}'])
    return {'L':L,'H':H,'vertices':len(v0),'cylinder_edges':len(e0),
            'mobius_edges':len(e1),'terminals':[v0[a],v0[b]],
            'counts_cylinder':c0,'counts_mobius':c1,
            'P_mobius_minus_cylinder_q_half':f'{delta}/{2**(len(v0)-2)}',
            'q_half_delta':delta/(2**(len(v0)-2))}

def gaussian_check(outdir):
    from scipy.special import expit
    from numpy.polynomial.hermite import hermgauss
    nodes,weights=hermgauss(100)
    results=[]
    for sigma in [0.,.2,1.,2.,4.]:
        # Gaussian expectation via Gauss-Hermite quadrature; purely numerical certification.
        p0=float(np.dot(weights,expit(sigma*math.sqrt(2)*nodes))/math.sqrt(math.pi))
        derivative=float(np.dot(weights,expit(sigma*math.sqrt(2)*nodes)*
                                    (1-expit(sigma*math.sqrt(2)*nodes)))/math.sqrt(math.pi))
        results.append({'sigma':sigma,'p_eff_at_mu_zero':p0,'dp_dmu_at_mu_zero':derivative})
        assert abs(p0-0.5)<2.e-14
        assert 0<derivative<=.25+1e-14
    with (outdir/'gaussian_quadrature.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(results[0]));wr.writeheader();wr.writerows(results)
    return results

def hex_ball(R):
    verts=[(i,j) for i in range(-R,R+1) for j in range(-R,R+1)
           if max(abs(i),abs(j),abs(i+j))<=R]
    vs,edges=create_graph(verts); idx={v:k for k,v in enumerate(vs)}
    root=idx[(0,0)]
    boundary={idx[v] for v in vs if max(abs(v[0]),abs(v[1]),abs(v[0]+v[1]))==R}
    return vs,adjacency(len(vs),edges),root,boundary

def one_arm_MC(outdir, seed=20261112, trials=3000):
    rng=np.random.default_rng(seed)
    rows=[]
    for R in [2,4,8,12,16]:
        vs,adj,origin,boundary=hex_ball(R)
        for p in [0.25,0.40,0.50,0.60,0.75]:
            success=0
            for t in range(trials):
                occupied=rng.random(len(vs))<(1-p)
                occupied[origin]=True # pinned reference terminal
                todo=[origin];seen={origin}; k=0;hit=False
                while k<len(todo):
                    curr=todo[k];k+=1
                    if curr in boundary:hit=True;break
                    for j in adj[curr]:
                        if occupied[j] and j not in seen:
                            seen.add(j);todo.append(j)
                success+=hit
            eps=math.sqrt(math.log(40)/(2*trials)) # confidence at least 95% for each single cell
            rows.append({'R':R,'p_measurement':p,'trials':trials,'success':success,
                         'estimate':success/trials,'hoeffding_95_halfwidth':eps,
                         'ci_lower':max(0,success/trials-eps),
                         'ci_upper':min(1,success/trials+eps)})
    with (outdir/'one_arm_mc.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    return {'seed':seed,'trials_per_point':trials,'number_of_points':len(rows),
            'single_point_95_Hoeffding_halfwidth':math.sqrt(math.log(40)/(2*trials)),
            'note':'Individual, not simultaneous, confidence statements; finite-size fits are not proofs.'}

def figures(outdir:Path):
    import matplotlib.pyplot as plt
    rows=list(csv.DictReader((outdir/'finite_exact.csv').open()))
    p=np.array([float(r['p_measurement']) for r in rows]); pr=np.array([float(r['P_entanglement_exact']) for r in rows])
    fig,ax=plt.subplots(figsize=(6.2,3.2)); ax.plot(p,pr,'o-',label='Exact 3 x 3 graph-state circuit')
    ax.set(xlabel='Measurement probability p',ylabel='Bell localization probability',xlim=(0,1),ylim=(0,1.03))
    ax.legend(frameon=False,fontsize=8);fig.tight_layout();fig.savefig(outdir.parent/'figures/finite_exact.pdf'); plt.close(fig)
    rows=list(csv.DictReader((outdir/'mobius_vs_cylinder.csv').open()))
    p=np.array([float(r['p_measurement']) for r in rows])
    fig,ax=plt.subplots(figsize=(6.2,3.2))
    for key,label in [('cylinder_P','Cylinder'),('mobius_P','Mobius')]:
        ax.plot(p,[float(r[key]) for r in rows],'-o',label=label)
    ax.set(xlabel='Measurement probability p',ylabel='Bell localization probability',xlim=(0,1),ylim=(0,1.03))
    ax.legend(frameon=False,fontsize=8);fig.tight_layout();fig.savefig(outdir.parent/'figures/twist_exact.pdf');plt.close(fig)
    rows=list(csv.DictReader((outdir/'one_arm_mc.csv').open()))
    fig,ax=plt.subplots(figsize=(6.2,3.3))
    for p in [.25,.40,.50,.60,.75]:
        a=[r for r in rows if float(r['p_measurement'])==p]
        xx=np.array([float(r['R']) for r in a]);yy=np.array([float(r['estimate']) for r in a]);
        err=float(a[0]['hoeffding_95_halfwidth'])
        ax.errorbar(xx,yy,yerr=err,fmt='o-',capsize=2,label=f'p={p:.2f}')
    ax.set(xlabel='Hexagonal radius R',ylabel='One-arm entanglement probability',ylim=(-.06,1.05))
    ax.legend(frameon=False,fontsize=8,ncol=2);fig.tight_layout();fig.savefig(outdir.parent/'figures/one_arm_mc.pdf');plt.close(fig)

    # Reproducible locality/measurement-basis diagram used in the manuscript.
    vs, edges = triangular_patch(3,3)
    pos={k:(i+j/2., j*math.sqrt(3)/2.) for k,(i,j) in enumerate(vs)}
    a=vs.index((0,1)); b=vs.index((2,1)); middle=vs.index((1,1))
    selected={a,b,middle}
    fig,ax=plt.subplots(figsize=(6.9,3.5))
    for i,j in edges:
        x0,y0=pos[i];x1,y1=pos[j]
        active=(i in selected and j in selected)
        ax.plot([x0,x1],[y0,y1],color='0.12' if active else '0.77',
                linewidth=2.5 if active else .85,zorder=1)
    for k,(i,j) in enumerate(vs):
        x,y=pos[k]
        if k in (a,b):
            ax.scatter(x,y,s=320,color='#234f78',edgecolors='black',linewidths=.5,zorder=3)
            ax.annotate('a' if k==a else 'b',(x,y),color='white',ha='center',va='center',
                        fontsize=11,weight='bold',zorder=4)
        elif k==middle:
            ax.scatter(x,y,s=320,color='#d4aa35',edgecolors='black',linewidths=.5,zorder=3)
            ax.annotate('X',(x,y),color='black',ha='center',va='center',
                        fontsize=10,weight='bold',zorder=4)
        else:
            ax.scatter(x,y,s=225,color='white',edgecolors='0.5',linewidths=1,zorder=3)
            ax.annotate('Z',(x,y),ha='center',va='center',fontsize=9,color='0.3',zorder=4)
    ax.text(4.2,1.62,'CZ on every edge',fontsize=10,ha='left',va='center')
    ax.text(4.2,1.22,'Pinned terminals: a, b',fontsize=9,ha='left',va='center')
    ax.text(4.2,.86,'X: selected path',fontsize=9,ha='left',va='center')
    ax.text(4.2,.50,'Z: remove off-path sites',fontsize=9,ha='left',va='center')
    ax.set_xlim(-.5,6.8);ax.set_ylim(-.35,2.25)
    ax.set_aspect('equal');ax.axis('off');fig.tight_layout()
    fig.savefig(outdir.parent/'figures/circuit_graph.pdf');plt.close(fig)


def main():
    cli=argparse.ArgumentParser();cli.add_argument('--outdir',default='../data');cli.add_argument('--trials',type=int,default=3000)
    args=cli.parse_args();outdir=Path(args.outdir).resolve();outdir.mkdir(exist_ok=True,parents=True)
    res={'exact_enumeration_and_statevector':exact_certificate(outdir),
         'mobius_boundary':mobius_certificate(outdir),
         'gaussian_noise':gaussian_check(outdir),
         'monte_carlo':one_arm_MC(outdir,trials=args.trials)}
    figures(outdir)
    with (outdir/'test_results.json').open('w') as f: json.dump(res,f,indent=2)
    print(json.dumps(res,indent=2))
if __name__=='__main__':main()
