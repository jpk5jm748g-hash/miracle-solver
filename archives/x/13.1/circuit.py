"""Gate-level compiler / statevector test and OpenQASM 3 output for a twisted Ising ring."""
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from simulate import X,Z,I,pauli,ring,product,norm

def make_gates(n=4,r=16,t=1.,twist=-1):
    gates=[]
    for _ in range(r):
        for i in range(n):
            j=(i+1)%n; a=.45*(twist if i==n-1 else 1)*t/r
            gates += [('cx',i,j),('rz',j,a),('cx',i,j)] # half ZZ step, Rz(a)
        for i in range(n): gates += [('rx',i,1.4*t/r)]
        for i in range(n):
            j=(i+1)%n; a=.45*(twist if i==n-1 else 1)*t/r
            gates += [('cx',i,j),('rz',j,a),('cx',i,j)]
    return gates

def matrix(g,n):
    name,i,p=g
    if name=='cx':
        U=np.zeros((2**n,2**n),complex)
        for k in range(2**n):
            row=k^((1<<(n-1-p)) if k&(1<<(n-1-i)) else 0); U[row,k]=1
        return U
    return expm(-.5j*p*pauli(n,i,X if name=='rx' else Z))

def main():
    n=4;r=16;gates=make_gates(n,r); U=np.eye(2**n,dtype=complex)
    for g in gates:U=matrix(g,n)@U
    A,B=ring(n,-1); _,S,_,_=product(A,B,1.,r)
    e=norm(U-S);assert e<1e-11
    lines=['OPENQASM 3.0;','include "stdgates.inc";',f'qubit[{n}] q;']
    for name,i,p in gates:
        lines.append(f'cx q[{i}], q[{p}];' if name=='cx' else f'{name}({p:.17g}) q[{i}];')
    Path(__file__).with_name('twisted_ring.qasm').write_text('\n'.join(lines)+'\n')
    Path(__file__).with_name('circuit_test.txt').write_text(f'Local dense circuit matrix comparison: {e:.16e}\nGates: {len(gates)}\nPASS (floating point; no device execution or routing)\n')
    print(e,len(gates))
if __name__=='__main__':main()
