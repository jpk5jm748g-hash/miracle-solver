#!/usr/bin/env python3
"""Independent upper/lower variational forms for G; exact rational evaluation.
The scalar source is a frozen R05 trial. Matrix intervals are outward rounded;
linear solves propose only. All vector coefficients and matrix intervals archived.
"""
import json, sys, math
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import numpy as np
import response_r05 as v
import helium_r04 as r
import hylleraas_cert as h
from observables_r03 import ru,rl,log_interval,outward
from gaussian_helium import PI
P=10**36; C=10**25

def floor(x): return x.numerator//x.denominator
def interval(x):
    if not isinstance(x,tuple):x=(x,x)
    return [floor(x[0]*P),-floor(-x[1]*P)]
def div(x,d):return (x[0]/d,x[1]/d)
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def sc(x,a):return (min(a*x[0],a*x[1]),max(a*x[0],a*x[1]))
def calc(a,b):
    lo=hi=0
    for c,(l,u) in zip(a,b):
        if c<0:l,u=u,l
        lo+=c*l;hi+=c*u
    return F(lo,P*C),F(hi,P*C)
def quad(a,M):
    lo=hi=0
    for i,x in enumerate(a):
        for j in range(i+1):
            c=x*a[j]*(1 if i==j else 2);l,u=M[i][j]
            if c<0:l,u=u,l
            lo+=c*l;hi+=c*u
    return F(lo,P*C*C),F(hi,P*C*C)
def midpoint(a):return np.array(a,dtype=float).mean(axis=-1)/P
@lru_cache(None)
def log(x):return log_interval(x)

def build(path,degree):
    a=json.loads(Path(path).read_text());z=F(a['zeta']);M=F(a['mass']);r.r3.configure(z)
    p=a['parity'];e=F(a['rayleigh']);L=F(a['lower']);U=F(a['upper']);beta=F(a['beta']);var=F(a['variance_upper'])
    q=min(var/(beta-e)**2,(e-L)/(beta-U));A=ru(2*q/(1+rl(1-q)));Y=2*A+ru(4*A*A+e-L);err=2*Y;eps=max(e-L,U-e)
    f={tuple(k):F(x) for k,x in zip(a['exponents'],a['coefficients']) if x};scale=max(map(abs,f.values()));f={k:x/scale for k,x in f.items()}
    den=h.I(v.m(r.pmul(f,f),v.w));assert den>0
    J=v.current(f,z);Pnum=v.plus((r.hnum_dict(f,z,F(1)),2),(r.hnum_dict(f,z,None),-2));P2=h.I(r.pmul(f,Pnum))/den
    basis=[];hb=[];ex=[]
    for i in range(degree+1):
        for j in range(degree-i+1):
            for k in range(degree-i-j+1):
                x={(i,j,k):F(1)};y={(i,j,k):F((-1)**(p+k))};basis.append((x,y));hb.append(v.Hvec(x,y,z,M));ex.append([i,j,k])
    n=len(basis);S=[[None]*n for _ in range(n)];B=[[None]*n for _ in range(n)];Q=[[None]*n for _ in range(n)];b=[];c=[]
    # Use the same differential polynomial identities, but shift the H numerator
    # before multiplying. This avoids cancellation in the exact Q evaluation.
    ab=[tuple(v.plus((hi,1),(v.m(fi,v.w),-e)) for hi,fi in zip(hh,bb)) for hh,bb in zip(hb,basis)]
    for i,x in enumerate(basis):
        b.append(interval(v.Ipair(x,J)/den));c.append(interval(div(v.invI(v.dotpoly(ab[i],J)),den)))
        for j in range(i+1):
            y=basis[j];s=h.I(v.m(v.dotpoly(x,y),v.w))/den;bb=v.Ipair(x,ab[j])/den;assert bb==v.Ipair(y,ab[i])/den
            qq=div(v.invI(v.dotpoly(ab[i],ab[j])),den)
            S[i][j]=S[j][i]=interval(s);B[i][j]=B[j][i]=interval(bb);Q[i][j]=Q[j][i]=interval(qq)
        if i%8==0:print('matrix row',i,'/',n,flush=True)
    # Exact source normalization is common to all matrix elements and trials.
    return {'source':path,'degree':degree,'exponents':ex,'P':P,'C':C,'S':S,'B':B,'Q':Q,'b':b,'c':c,'source_error':str(h.ceil12(err)),'energy_error':str(h.ceil12(eps)),'P2':outward(P2,P2),'energy_upper':str(U)}

def points(data,obs,grid,old=None):
    S,B,Q,b,c=[data[k] for k in ['S','B','Q','b','c']];d=F(data['source_error']);eps=F(data['energy_error']);Plo,Phi=map(F,data['P2']);mlo,mhi=map(F,obs['current_norm_squared']);Dlo,Dhi=map(F,obs['D_exact']);mi=F(obs['TRK_inverse_moment']);gap=F(obs['dipole_gap_lower']);assert gap>0
    SS,BB,QQ=map(midpoint,(S,B,Q));bv,cv=map(midpoint,(b,c));ds=np.sqrt(SS.diagonal());ss=SS/ds[:,None]/ds[None,:];bb=BB/ds[:,None]/ds[None,:];qq=QQ/ds[:,None]/ds[None,:];bs=bv/ds;cs=cv/ds
    def proposal(M,u):return [round(float(x)*C) for x in np.linalg.solve(M,u)/ds]
    def cert(y):
        s=quad(y,S);bq=quad(y,B);q=quad(y,Q);b0=calc(y,b);c0=calc(y,c);assert s[1]>=0 and q[1]>=0
        n=ru(s[1]);an=ru(q[1]);ce=2*d*an+2*eps*ru(mhi)*n
        return s,bq,q,b0,c0,n,an,ce
    result=[]
    for j,k in enumerate(grid):
        if k==0:result.append({'k':'0','G':outward(mlo,mhi),'J_lower':'0'});continue
        if old:
            yy=old[str(k)];yr,yl,yj=yy['coeff_R'],yy['coeff_G'],yy['coeff_J']
        else:
            yr=proposal(bb+float(k)*ss,bs);yl=proposal(qq+float(k)*bb,cs);yj=proposal(bb+float(k)*ss,cs)
        s,bq,q,b0,c0,n,an,ce=cert(yr)
        rlo=2*b0[0]-bq[1]-k*s[1]-(2*d*n+eps*s[1]);rhi=2*b0[1]-bq[0]-k*s[0]+2*d*n+eps*s[1]
        residual=Phi+q[1]+2*k*bq[1]+k*k*s[1]-2*(c0[0]+k*b0[0]);assert residual>=0
        rhi+=(ru(residual)+d+eps*n)**2/(gap+k)
        g0=max(F(0),mlo-k*rhi,mlo*mlo/(mlo+k*mi));g1=min(mhi-k*max(F(0),rlo),Dhi*mhi/(Dhi+k*mhi))
        s,bq,q,b0,c0,n,an,ce=cert(yl)
        # Lower G: 2<v,Ay> - ||Ay||² - k<y,Ay>.
        direct=2*c0[0]-ce-(an+eps*n)**2-k*(bq[1]+eps*s[1])
        s,bq,q,b0,c0,n,an,ce=cert(yj)
        # Lower J: 2<v,Ay> - <y,(A+k)y>.
        jlo=max(F(0),2*c0[0]-ce-bq[1]-(k+eps)*s[1]);direct_hi=(Dhi-jlo)/k
        gl=max(g0,direct);gu=min(g1,direct_hi);assert 0<=gl<=gu,(k,float(gl),float(gu))
        result.append({'k':str(k),'G':outward(gl,gu),'G_R':outward(g0,g1),'J_lower':str(h.floor12(jlo)),'coeff_R':yr,'coeff_G':yl,'coeff_J':yj})
        if j%24==0:print('point',str(k),'G',float(gl),float(gu),flush=True)
    return result

def integrate(pts,obs,U,tail,prior):
    # Convex midpoint and trapezoid enclosures, also optimize over cutoff.
    Dlo,Dhi=map(F,obs['D_exact']);mlo,mhi=map(F,obs['current_norm_squared']);mi=F(obs['TRK_inverse_moment']);CN=F(obs['contact_nuclear_exact'][1]);UN=F(obs['nuclear_trace_upper']);BN=F(tail['laplacian_true_norm_upper']);lo,hi=map(F,prior);bestL=bestU=None;records=[]
    mp={F(p['k']):tuple(map(F,p['G'])) for p in pts};js={F(p['k']):F(p['J_lower']) for p in pts};g=sorted(mp)[::2];assert all((a+b)/2 in mp for a,b in zip(g,g[1:]));Ilo=Ihi=F(0)
    for a,K in zip(g,g[1:]):
        l,u=mp[a];L,H=mp[K];mid=(a+K)/2
        # G convex and decreasing; exact analytic Jensen bounds also valid.
        jl=mlo*mlo/mi*(log(1+K*mi/mlo)[0]-log(1+a*mi/mlo)[1]);ju=Dhi*(log(1+K*mhi/Dhi)[1]-log(1+a*mhi/Dhi)[0]);
        Ilo+=max((K-a)*mp[mid][0],jl);Ihi+=min((K-a)*(u+H)/2,ju)
        # Tail >= max(J(K), D log(1+D/(Km))) by spectral Jensen and scaling.
        tailL=max(js[K]/Dhi,(Dlo-K*H)/Dhi,log(1+Dlo/(K*mhi))[0]);candidate=log(2*K)[0]-Ihi/Dlo+tailL
        if candidate>lo:lo=candidate;bestL=str(K)
        if K>=64:
            tails=[]
            for ap in [F(1,4),F(3,8),F(7,16),F(15,32),F(31,64)]:
                b=1-(2/(F(1,2)-ap)+U)/K
                if b<=0:continue
                c=16*PI[1]**3*UN**2/rl(ap*b);af=4*ru(4*PI[1]*CN/rl(ap*b));bf=16*BN/rl(b)
                tails.extend([2*c/rl(K),2*af*af/rl(K)+F(8,3)*af*bf/(rl(K)*rl(rl(K)))+bf*bf/K])
            T=min(tails);candidate=log(2*K)[1]-Ilo/Dhi+T/Dlo
            if candidate<hi:hi=candidate;bestU=str(K)
            if K in [F(64),F(128),F(256),F(512),F(1024),F(2048),F(4096)]:records.append({'K':str(K),'I':outward(Ilo,Ihi),'tail_upper':str(h.ceil12(T)),'combined':outward(lo,hi)})
    assert lo<=hi
    return {'bethe_interval':outward(lo,hi),'best_lower_cutoff':bestL,'best_upper_cutoff':bestU,'integrals':records}

def main():
    path='he_r04_26_1_finite.json';degree=int(sys.argv[1]) if len(sys.argv)>1 else 5
    obs=json.loads(Path('observables_r05_results.json').read_text())[0];tail=json.loads(Path('vector_tail_r05_results.json').read_text());prior=tail['bethe_interval']
    # Dyadic grid with four cells per octave and midpoint nodes; all nodes rational.
    endpoints=[F(0)]+[F(2)**j*(1+F(i,4)) for j in range(-5,12) for i in range(4)]+[F(4096)];grid=sorted(set(endpoints+[(a+b)/2 for a,b in zip(endpoints,endpoints[1:])]))
    name='response_r06_matrix.json';data=build(path,degree) if not Path(name).exists() else json.loads(Path(name).read_text());assert data['degree']==degree;Path(name).write_text(json.dumps(data,separators=(',',':'))+'\n');print('matrix ready',len(data['S']),flush=True)
    pts=points(data,obs,grid);out=integrate(pts,obs,F(data['energy_upper']),tail,prior);out.update({'source':path,'basis_size':len(data['S']),'points':pts});Path('response_r06_results.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print({k:v for k,v in out.items() if k!='points'},flush=True)
if __name__=='__main__':main()
