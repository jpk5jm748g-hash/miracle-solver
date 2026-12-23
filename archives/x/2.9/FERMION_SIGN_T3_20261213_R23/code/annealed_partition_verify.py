#!/usr/bin/env python3
"""Independent annealed partition-ratio test on two half-filled Möbius rings."""
from pathlib import Path
import json
import numpy as np
from finite_density_ring_array import ring_data, conditional_path_exact, full_two_ring_z2


def main():
    rng=np.random.default_rng(20261117)
    w=4;k=2; beta=.9; M=2;t=.73;J=.071
    U=np.array([1.2,.7,1.5,.9]);v=np.array([.1,-.13,.03,0.])
    data=ring_data(w,k,t,-1,beta,M,U,v)
    exact0=full_two_ring_z2(data,np.zeros(w))['Z2']
    exactJ=full_two_ring_z2(data,np.full(w,J))['Z2']
    num_stages=5; independent=450; lengths=19
    estimated=1.; stage=[]
    for j in range(num_stages):
        tj=j/num_stages
        phi=np.full(w,tj*J)
        values=[]
        for s in range(independent):
            paths=rng.integers(0,data['dim'],size=(2,M))
            for it in range(lengths):
                r=int(rng.integers(2))
                paths[r]=conditional_path_exact(data,[paths[1-r]],[phi],rng)
            interaction=data['dt']*J*np.sum(data['m'][paths[0]]*data['m'][paths[1]])
            values.append(float(np.exp(-interaction/num_stages)))
        ratio=float(np.mean(values));estimated*=ratio
        stage.append(dict(step=j+1,mean=ratio,std_error=float(np.std(values,ddof=1)/np.sqrt(independent))))
    expected=exactJ/exact0
    result=dict(beta=beta, w=w, k=k, M=M, transverse_coupling=J,
                alpha=float(np.tanh(beta*w*J)),num_stages=num_stages,
                independent_chains_per_stage=independent,heatbath_updates_per_chain=lengths,
                exact_partition_ratio=float(expected),annealed_estimate=float(estimated),
                relative_error=float(estimated/expected-1),stage_means=stage)
    out=Path('results')
    out.mkdir(parents=True,exist_ok=True)
    (out/'annealed_partition_validation.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
