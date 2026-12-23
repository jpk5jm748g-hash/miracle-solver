"""Rigorous fixed feasible witness for the R>=16 partial-refresh design.
Stationary distribution: truncated positive regenerative series with uniform tail.
No claim of a global optimum under the precision constraint.
"""
from mpmath import iv
import mpmath,json
from pathlib import Path
iv.dps=45
I=iv.mpf
Z=[(0,0),(0,1),(1,0),(1,1)];sw=[0,2,1,3]

def dot(v,P):return [sum((v[i]*P[i][j] for i in range(len(v))),I(0)) for j in range(len(P[0]))]
def add(*vs):return [sum(a,I(0)) for a in zip(*vs)]
def scale(a,v):return [a*b for b in v]
def mat(n):return [[I(0) for _ in range(n)] for _ in range(n)]
def main():
    x,y,e,w=map(I,['1.51239323','3.05157577','.00862050','.02279134']);l=iv.sin(w)**2;E=I('.02')*iv.log((1-2*e)/e);q=[1-2*e,e,e]
    ph=1/(1+iv.exp(I('.5')));pc=1/(1+iv.exp(I(2)));a=iv.exp(-y);s=iv.sin(x)**2;d=(1-a)*(ph-pc)/(1-a+2*a*s);b=ph+pc-2*ph*pc-(ph-pc)*(ph-pc-d)/(1+a);mh=(ph+pc+d)/2;mc=(ph+pc-d)/2;xy=(mh+mc-b)/2;pi=[1-mh-mc+xy,mc-xy,mh-xy,xy]
    M=mat(4);B=mat(4)
    for i in range(4):
        M[i][i]+=1-s;M[i][sw[i]]+=s
        pr=[a*Z[i][0]+(1-a)*ph,a*Z[i][1]+(1-a)*pc]
        for j in range(4):B[i][j]=(pr[0] if Z[j][0] else 1-pr[0])*(pr[1] if Z[j][1] else 1-pr[1])
    retain,P,R,R2,Q=map(lambda _:mat(12),range(5))
    for i in range(4):
      for b0 in range(3):
       for j in range(4):
        J=Z[i][0]-Z[j][0];r=(b0+J)%3;Y=[0,1,-1][r]
        for k in range(4):
         p=M[i][j]*B[j][k];retain[3*i+b0][3*k+r]+=p
         for bp in range(3):
            p1=p*(l*(r==bp)+(1-l)*q[bp]);u,v=3*i+b0,3*k+bp;P[u][v]+=p1;R[u][v]+=p1*Y;R2[u][v]+=p1*Y*Y;Q[u][v]+=p1*E*(int(r!=0)-int(bp!=0))
    # stationary p=(1-l)*sum(l^k (pi*q) retain^k). Each omitted component <=l^L.
    p0=[z*t for z in pi for t in q];v=p0[:];p=[I(0)]*12;L=14
    for k in range(L):p=add(p,scale((1-l)*l**k,v));v=dot(v,retain)
    p=[z+I([0,(l**L).b]) for z in p]
    heat=sum(dot(p,Q),I(0));T=x+y+I('.2')+4*iv.pi/30+E+(iv.pi/2-w)/5;power=(s*d-heat-I('.005'))/T
    m=[I(0)]*12;v=[I(0)]*12;mass=p[:]
    for _ in range(100):v=add(dot(v,P),scale(2,dot(m,R)),dot(mass,R2));m=add(dot(m,P),dot(mass,R));mass=dot(mass,P)
    mean=sum(m,I(0));var=sum(v,I(0))-mean**2;precision=mean**2/var;err=2*e+l*(1-2*e)
    assert var.a>0 and precision.a>I(16) and err.b<I('.02') and E.b<I('.2') and power.a>I('.03443890') and power.a>I('.03443500')
    data=dict(backend='mpmath.iv',version=mpmath.__version__,digits=iv.dps,stationary_series_terms=L,stationary_component_tail=str(l**L),candidate=['1.51239323','3.05157577','.00862050','.02279134'],reward_mean=str(mean),reward_variance=str(var),precision=str(precision),error=str(err),power=str(power),memory_heat=str(heat),previous_constrained_global_upper='.03443500',new_constrained_global_lower='.03443890',new_constrained_global_upper='.0355066630',scope='certified feasible improvement; global upper inherited from unrestricted R07 certificate, not a tight constrained optimum',status='PASS')
    Path(__file__).with_name('certificate_precision_witness_r07.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
if __name__=='__main__':main()
