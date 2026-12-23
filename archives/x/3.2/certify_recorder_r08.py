"""Outward-rounded verification of one rational full-rank recorder design.
Stationary positive renewal expansion plus exact pair/triple path contractions.
"""
from pathlib import Path
import json, mpmath
from mpmath import iv
from certify_calibrated_r07 import mat, dot, add, scale, det, Z, sw
iv.dps=45; I=iv.mpf

def main():
    z=['1.52993388','3.47462078','.00649536','.00884199','.00657266'];x,y,e,w,u=map(I,z);N=100
    l=iv.sin(w)**2;s=iv.sin(x)**2;a=iv.exp(-y);ph=1/(1+iv.exp(I('.5')));pc=1/(1+iv.exp(I(2)))
    d=(1-a)*(ph-pc)/(1-a+2*a*s);b=ph+pc-2*ph*pc-(ph-pc)*(ph-pc-d)/(1+a);mh=(ph+pc+d)/2;mc=(ph+pc-d)/2;xy=(mh+mc-b)/2;pi=[1-mh-mc+xy,mc-xy,mh-xy,xy]
    q=[1-2*e,e,e];E=I('.02')*iv.log(q[0]/q[1]);qr=[1-2*u,u,u];Er=I('.02')*iv.log(qr[0]/qr[1]);M=mat(4);B=mat(4)
    for i in range(4):
      M[i][i]+=1-s;M[i][sw[i]]+=s;pr=[a*Z[i][0]+(1-a)*ph,a*Z[i][1]+(1-a)*pc]
      for j in range(4):B[i][j]=(pr[0] if Z[j][0] else 1-pr[0])*(pr[1] if Z[j][1] else 1-pr[1])
    retain=mat(12);Q=mat(12);P=[mat(12) for _ in range(3)]
    for i in range(4):
      for b0 in range(3):
       for j in range(4):
        r=(b0+Z[i][0]-Z[j][0])%3
        for k in range(4):
         z0=M[i][j]*B[j][k];retain[3*i+b0][3*k+r]+=z0
         for bp in range(3):
            z1=z0*(l*int(r==bp)+(1-l)*q[bp]);A,D=3*i+b0,3*k+bp;P[r][A][D]+=z1;Q[A][D]+=z1*E*(int(r!=0)-int(bp!=0))
    p0=[z*t for z in pi for t in q];v=p0[:];p=[I(0)]*12;L=14
    for k in range(L):p=add(p,scale((1-l)*l**k,v));v=dot(v,retain)
    p=[z+I([0,(l**L).b]) for z in p]
    nu=[[I(0)]*3 for _ in range(4)]
    for i in range(4):
      for b0 in range(3):
       for j in range(4):
        r=(b0+Z[i][0]-Z[j][0])%3
        for k in range(4):nu[k][r]+=p[3*i+b0]*M[i][j]*B[j][k]
    target=[I(0),I(1),I(-1)];F=[];noise=I(0)
    for r in range(3):
        K=[[(1-l)*q[(k-j)%3]+l*int(k==(r+j)%3) for k in range(3)] for j in range(3)];dk=det(K);assert dk.a>0
        f=[det([[target[i] if j==c else K[i][j] for j in range(3)]for i in range(3)])/dk for c in range(3)];F.append(f)
        vv=[sum(K[j][k]*f[k]**2 for k in range(3))-target[j]**2 for j in range(3)]
        noise+=sum(nu[i][r]*M[i][j]*vv[(Z[i][0]-Z[j][0])%3]for i in range(4) for j in range(4))
    D=[[(1-3*u)*int(i==j)+u for j in range(3)] for i in range(3)];Di=[[(int(i==j)-u)/(1-3*u) for j in range(3)] for i in range(3)]
    G=[[sum(Di[i][k]*F[k][t]*Di[j][t] for k in range(3) for t in range(3)) for j in range(3)] for i in range(3)]
    v1=[dot(p,Pr) for Pr in P];p1=[sum(v,I(0)) for v in v1];v2=[[dot(v1[r],P[t]) for t in range(3)] for r in range(3)];p2=[[sum(v2[r][t],I(0)) for t in range(3)] for r in range(3)];p3=[[[sum(dot(v2[r][t],P[k]),I(0)) for k in range(3)] for t in range(3)] for r in range(3)]
    cv=[[sum(D[i][k]*G[k][t]**2*D[j][t] for k in range(3) for t in range(3))-F[i][j]**2 for j in range(3)] for i in range(3)]
    ac=[[[sum(D[j][z]*sum(D[i][k]*G[k][z] for k in range(3))*sum(G[z][t]*D[k0][t] for t in range(3)) for z in range(3))-F[i][j]*F[j][k0] for k0 in range(3)] for j in range(3)] for i in range(3)]
    addv=N*sum(p2[i][j]*cv[i][j] for i in range(3) for j in range(3))+2*(N-1)*sum(p3[i][j][k]*ac[i][j][k] for i in range(3) for j in range(3) for k in range(3))
    mu=s*d;v=s*b-mu**2;C=s*a*(s*(b-d**2)-2*v);lam=a*(1-2*s);V=N*v+2*C*sum((N-i)*lam**(i-1)for i in range(1,N));R=(N*mu)**2/(V+N*noise+addv)
    Qm=sum(dot(p,Q),I(0));Qr=Er*(1-3*u)*(p1[1]+p1[2]);T=x+y+I('.2')+4*iv.pi/30+E+(iv.pi/2-w)/5
    Tblock=(N+1)*(T+2*iv.pi/30)+iv.pi/10;W=(N+1)*(mu-Qm-I('.005')-Qr);Pow=W/Tblock; margin=W-I('.02')*Tblock
    err=2*e+l*(1-2*e);assert R.a>I('16.001');assert Pow.a>I('.02525129');assert err.b<I('.02') and Er.b<I('.2') and E.b<I('.2');assert margin.a>I('3.31')
    out=dict(status='PASS',candidate=z,digits=iv.dps,backend=mpmath.__version__,renewal_terms=L,component_tail=str(l**L),recorded_precision=str(R),recorded_power=str(Pow),block_net_work=str(W),block_time=str(Tblock),memory_heat_per_copy=str(Qr),memory_gap=str(Er),internal_heat=str(Qm),physical_variance=str(V),internal_noise=str(N*noise),recording_noise=str(addv),clock_export_margin_at_power_002=str(margin),scope='Finite bank and ideal prescribed switched gates; downstream clock, actual classical readout/export and nonstationary startup not included. Feasible point, not global optimum.')
    Path('certificate_recorder_r08.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
