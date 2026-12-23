#!/usr/bin/env python3
"""Construct the zero-twist QWZ many-body matrix exactly over Z[i].
No floating point or transcendental functions are used in this file.
The returned A, B are integer arrays represented as Python lists, such that
    2 H = A + i B.
Fock basis is sorted by combinations of orbital indices, not by bitmask.
"""
import itertools

def orbital(x,y,a,Lx):return 2*(y*Lx+x)+a

def neighbor_edges(Lx,Ly):
    edges=set()
    for y in range(Ly):
        for x in range(Lx):
            site=y*Lx+x
            for dx,dy in [(1,0),(0,1)]:
                other=((y+dy)%Ly)*Lx+(x+dx)%Lx
                if other!=site:edges.add(tuple(sorted((site,other))))
    return sorted(edges)

def build_zero_twist_exact(Lx=2,Ly=3,N=2,U=2,V=1,mass=-1):
    """Return 2*H as real and imaginary integer matrices in N-particle sector."""
    assert isinstance(U,int) and isinstance(V,int) and isinstance(mass,int)
    nsite=Lx*Ly; norb=2*nsite
    ar=[[0]*norb for _ in range(norb)]
    bi=[[0]*norb for _ in range(norb)]
    TXR=((1,0),(0,-1));TXI=((0,1),(1,0))
    TYR=((1,1),(-1,-1));TYI=((0,0),(0,0))
    for y in range(Ly):
        for x in range(Lx):
            site=orbital(x,y,0,Lx)
            ar[site][site]+=2*mass
            ar[site+1][site+1]-=2*mass
            for dx,dy,TR,TI in ((1,0,TXR,TXI),(0,1,TYR,TYI)):
                dest=orbital((x+dx)%Lx,(y+dy)%Ly,0,Lx)
                for aa in range(2):
                    for bb in range(2):
                        i=dest+aa;j=site+bb
                        ar[i][j]+=TR[aa][bb]
                        bi[i][j]+=TI[aa][bb]
                        ar[j][i]+=TR[aa][bb]
                        bi[j][i]-=TI[aa][bb]
    assert all(ar[i][j]==ar[j][i] and bi[i][j]==-bi[j][i] for i in range(norb) for j in range(norb))
    states=[sum(1<<i for i in occ) for occ in itertools.combinations(range(norb),N)]
    idx={s:j for j,s in enumerate(states)}
    size=len(states)
    Hre=[[0]*size for _ in range(size)]
    Him=[[0]*size for _ in range(size)]
    edges=neighbor_edges(Lx,Ly)
    one_body_terms=[(i,j,ar[i][j],bi[i][j]) for i in range(norb) for j in range(norb) if i!=j and (ar[i][j] or bi[i][j])]
    for p,s in enumerate(states):
        n=[((s>>(2*r))&1)+((s>>(2*r+1))&1) for r in range(nsite)]
        onsite_pairs=sum(((s>>(2*r))&1)*((s>>(2*r+1))&1) for r in range(nsite))
        neighbor_pairs=sum(n[a]*n[b] for a,b in edges)
        Hre[p][p]=sum(ar[j][j] for j in range(norb) if (s>>j)&1)+2*(U*onsite_pairs+V*neighbor_pairs)
        for i,j,re,im in one_body_terms:
            if ((s>>j)&1)==0 or ((s>>i)&1)==1:continue
            r=s^(1<<j)
            left=(s&((1<<j)-1)).bit_count()
            right=(r&((1<<i)-1)).bit_count()
            sign=-1 if (left+right)%2 else 1
            dest=r^(1<<i)
            q=idx[dest]
            Hre[q][p]+=sign*re
            Him[q][p]+=sign*im
    assert all(Hre[i][j]==Hre[j][i] and Him[i][j]==-Him[j][i] for i in range(size) for j in range(size))
    return Hre,Him

def realification_integer_shift(Hre,Him,num,den):
    """Integer matrix: 2*den*[realify(H - (num/den) I)], positive scale."""
    assert den>0
    n=len(Hre); m=2*n
    out=[[0]*m for _ in range(m)]
    for i in range(n):
        for j in range(n):
            r=den*Hre[i][j]-(2*num if i==j else 0)
            b=den*Him[i][j]
            out[i][j]=r
            out[i+n][j+n]=r
            out[i][j+n]=-b
            out[i+n][j]=b
    assert all(out[i][j]==out[j][i] for i in range(m) for j in range(i))
    return out

if __name__=='__main__':
    A,B=build_zero_twist_exact()
    print('size=',len(A),'maxA=',max(abs(x) for row in A for x in row),
          'maxB=',max(abs(x) for row in B for x in row))
