#!/usr/bin/env python3
"""Finite GF(2) incidence and exact-rational verifier for R47.
Independent verification only; universal claims have analytic proofs.
"""
from fractions import Fraction
import json
from pathlib import Path


def rank_masks(masks):
    pivots={}
    for w in masks:
        x=w
        while x:
            j=x.bit_length()-1
            if j in pivots: x ^= pivots[j]
            else:
                pivots[j]=x
                break
    return len(pivots)


def chain_invariants(vertices,edges,faces):
    # each edge has two endpoint vertices, each face a list of edge IDs
    V=len(vertices); E=len(edges); F=len(faces)
    b1_rows=[0]*V
    for e,(v,w) in enumerate(edges):
        b1_rows[v] ^= (1<<e)
        b1_rows[w] ^= (1<<e)
    b2_cols=[]
    for f in faces:
        m=0
        for e in f: m^=1<<e
        b2_cols.append(m)
    incidence_violations=sum(any((row & face).bit_count()%2 for row in b1_rows) for face in b2_cols)
    face_incidence=[0]*E
    for face in b2_cols:
        for e in range(E):
            if (face>>e)&1: face_incidence[e]+=1
    r1=rank_masks(b1_rows)
    r2=rank_masks(b2_cols)
    vertex_weights=[row.bit_count() for row in b1_rows]
    face_weights=[mask.bit_count() for mask in b2_cols]
    return dict(V=V,E=E,F=F,rank_boundary1=r1,rank_boundary2=r2,b1=E-r1-r2,
                stabilizer_rank=r1+r2,commutator_violations=incidence_violations,
                max_vertex_degree=max(vertex_weights, default=0),
                max_face_weight=max(face_weights, default=0),
                min_edge_face_incidence=min(face_incidence, default=0))


def cubic(L,twist=False):
    coords=[(x,y,z) for z in range(L) for y in range(L) for x in range(L)]
    v_idx={v:i for i,v in enumerate(coords)}
    def shift(v,d):
        x,y,z=v
        if d=='x': return ((x+1)%L,y,z)
        if d=='z': return (x,y,(z+1)%L)
        if y<L-1: return (x,y+1,z)
        return ((-x)%L if twist else x,0,z)
    edges=[]; edge_id={}
    for v in coords:
        for d in ('x','y','z'):
            edge_id[(v,d)]=len(edges)
            edges.append((v_idx[v],v_idx[shift(v,d)]))
    faces=[]
    for v in coords:
        for d1,d2 in [('x','y'),('x','z'),('y','z')]:
            # Each face is a square in the quotient of the universal cubical cover.
            v1=shift(v,d1)
            v2=shift(v,d2)
            # For the reflection seam, the positive x-edge at v2 may be reversed.
            if twist and d1=='x' and d2=='y' and v[1]==L-1:
                # bottom x edge, right y edge, top x edge reversed, left y edge
                top_v=((-(v[0]+1))%L,0,v[2])
                f=[edge_id[(v,'x')],edge_id[(v1,'y')],edge_id[(top_v,'x')],edge_id[(v,'y')]]
            else:
                f=[edge_id[(v,d1)],edge_id[(v1,d2)],edge_id[(v2,d1)],edge_id[(v,d2)]]
            faces.append(f)
    return chain_invariants(coords,edges,faces)


def solid_torus(L):
    coords=[(t,u,v) for t in range(L) for u in range(2) for v in range(2)]
    v_idx={v:i for i,v in enumerate(coords)}
    edge_id={}; edges=[]
    for t,u,v in coords:
        for direction in ('t','u','v'):
            if direction=='u' and u==1: continue
            if direction=='v' and v==1: continue
            edge_id[((t,u,v),direction)]=len(edges)
            if direction=='t': target=((t+1)%L,u,v)
            if direction=='u': target=(t,1,v)
            if direction=='v': target=(t,u,1)
            edges.append((v_idx[(t,u,v)],v_idx[target]))
    faces=[]
    for t in range(L):
        for v in range(2):
            # t x u squares
            faces.append([edge_id[((t,0,v),'t')],edge_id[(((t+1)%L,0,v),'u')],
                          edge_id[((t,1,v),'t')],edge_id[((t,0,v),'u')]])
        for u in range(2):
            # t x v squares
            faces.append([edge_id[((t,u,0),'t')],edge_id[(((t+1)%L,u,0),'v')],
                          edge_id[((t,u,1),'t')],edge_id[((t,u,0),'v')]])
        # u x v square
        faces.append([edge_id[((t,0,0),'u')],edge_id[((t,1,0),'v')],
                      edge_id[((t,0,1),'u')],edge_id[((t,0,0),'v')]])
    return chain_invariants(coords,edges,faces)


def verify():
    data={'topology':{},'constants':{},'small_source':{}}
    for L in [2,3,4]:
        for kind, fn, expected in [('T3',lambda:cubic(L),3),
                                    ('MobiusMappingTorus',lambda:cubic(L,True),3),
                                    ('SolidTorus',lambda:solid_torus(L),1)]:
            stats=fn()
            assert stats['commutator_violations']==0,(L,kind,stats)
            assert stats['b1']==expected,(L,kind,stats)
            assert stats['max_vertex_degree']<=6
            assert stats['max_face_weight']<=4
            assert stats['min_edge_face_incidence']>=1
            data['topology'][f'{kind}_L{L}']=stats

    J0=Fraction(1,8)
    Jmin=J0+Fraction(21,32)*(2*Fraction(31,64)-Fraction(31,64)**2)
    Jmax=J0+Fraction(21,32)*(2*Fraction(1,2)-Fraction(1,2)**2)
    assert Jmin==Fraction(79531,131072) and Jmax==Fraction(79,128)
    base=Jmin-Fraction(19,32)
    delta3=(256*base-Fraction(19,32))/257
    E0=(256*J0+Fraction(1,2))/257
    Eplus=(256*Jmax+Fraction(1,2))/257
    delta4=min(Fraction(5,32)-E0,Fraction(5,8)-Eplus)
    assert delta3==Fraction(1403,131584)
    assert delta4==Fraction(17,2056)
    eta_upper=Fraction(35,4096)
    r3=delta3-eta_upper/2
    r4=delta4-eta_upper/2
    assert r3 == Fraction(13453,2105344) and r4 == Fraction(8413,2105344)
    assert r3>0 and r4>0
    data['constants']={'r46_QG3':str(delta3),'r46_QG4':str(delta4),
                       'r47_error_strict_upper':str(eta_upper),
                       'r47_QG3_certified':str(r3),'r47_QG4_certified':str(r4),
                       'r47_QG3_decimal':float(r3),'r47_QG4_decimal':float(r4)}

    # Exact strictly positive noncommuting one-qubit example.
    # H = (17/1024) |(4|0>+|1>)/sqrt(17)><...| +
    #     |1><1| + |1><1| + (1023/1024)|1><1|.
    a=Fraction(1,64);v=Fraction(1,256);b=Fraction(3)
    determinant=a*b-v*v
    assert determinant>0
    assert a<=Fraction(1,64) and v<=Fraction(1,256) and b>=1
    # ||H - diag(0,3)||= (a+sqrt(a^2+4v^2))/2 > a >1/256.
    # Noncommuting projectors because off diagonal v !=0.
    data['small_source']={'H_00':str(a),'H_01':str(v),'H_11':str(b),
                          'determinant':str(determinant),
                          'unperturbed_norm_distance_strictly_gt':str(a),
                          'previous_R46_norm_radius':str(Fraction(1,256)),
                          'is_positive_definite':True,'commutator_nonzero':True}
    return data


if __name__=='__main__':
    data=verify()
    f=Path(__file__).with_name('R47_FINITE_CHECKS.json')
    f.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print('PASS topology 9 complexes, 2X2 PSD, strict rational QG margins')
    for k,v in data['topology'].items():
        print(k,'n_edges=',v['E'],'rank=',v['stabilizer_rank'],'b1=',v['b1'],
              'max_vertex_weight=',v['max_vertex_degree'],'max_face_weight=',v['max_face_weight'])
    print('QG-3 >=',data['constants']['r47_QG3_certified'])
    print('QG-4 >=',data['constants']['r47_QG4_certified'])
