"""Compile the actual R02 degree-14 ancilla factors to a fixed rational SU(2)
alphabet. Float continued fractions propose integer powers; acceptance is exact.
The controlled walk and inverse walk are still abstract oracles.
"""
from fractions import Fraction as F
from math import isqrt,atan2,acos,pi
import re,json
from pathlib import Path
S=10**28
P=Path(__file__).parent

def up(x,scale=S):return F((x.numerator*scale+x.denominator-1)//x.denominator,scale)
def rootup(x,scale=10**12):
 assert x>=0
 a=x.numerator*scale*scale;b=x.denominator;n=isqrt(a//b)
 return F(n+(n*n*b<a),scale)
def cmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cj(a):return (a[0],-a[1])
def cadd(a,b):return (a[0]+b[0],a[1]+b[1])
def abs2(a):return a[0]*a[0]+a[1]*a[1]
def mul_fixed(a,b):
 (x,e),(y,f)=a,b
 return tuple(v//S for v in cmul(x,y)),up(e+f+e*f+F(2,S))
def pow_fixed(n):
 base=((3*S//5,(4 if n>=0 else -4)*S//5),F(0));out=((S,0),F(0));n=abs(n)
 while n:
  if n&1:out=mul_fixed(out,base)
  n//=2
  if n:base=mul_fixed(base,base)
 return tuple(F(x,S) for x in out[0]),out[1]
def parse(s):
 a=b=F(0)
 for t in re.findall(r'[+-]?[^+-]+',s.replace(' ','')):
  if 'I' in t:
   t=t.replace('*I','').replace('I','1');b+=F(t)
  else:a+=F(t)
 return (a,b)
def proposal(a,qmax):
 # Z^u Y^v Z^w maps |0> to (e^{i(u+w)theta}cos(v theta),
 # e^{i(w-u)theta}sin(v theta)). Negative integers use inverse gates.
 x,y=[complex(float(r),float(i)) for r,i in a];p0=atan2(x.imag,x.real);p1=atan2(y.imag,y.real)
 angles=((p0-p1)/2,atan2(abs(y),abs(x)),(p0+p1)/2)
 frac=F(acos(.6)/(2*pi)).limit_denominator(qmax);p,q=frac.numerator,frac.denominator
 inv=pow(p,-1,q)
 return [((round((t/(2*pi))*q)*inv+q//2)%q)-q//2 for t in angles]
def verify(a,words):
 u,v,w=[pow_fixed(n) for n in words];z,y,x=u[0],v[0],w[0]
 c=cmul(z,x);d=cmul(cj(z),x)
 vec=[tuple(y[0]*k for k in c),tuple(y[1]*k for k in d)]
 err=up((1+u[1])*(1+v[1])*(1+w[1])-1)
 na=sum(abs2(k) for k in a);nv=sum(abs2(k) for k in vec)
 dot=cadd(cmul(cj(a[0]),vec[0]),cmul(cj(a[1]),vec[1]))
 # Projector-angle bound on exact native output vector.
 residual=nv-abs2(dot)/na
 return up(rootup(residual)+err,10**12)
def compile_vector(a,tol=F(5,10**6)):
 for qmax in (1000,10000,100000,1000000,10000000,100000000):
  w=proposal(a,qmax);e=verify(a,w)
  if e<=tol:return {'powers_ZYZ':w,'projector_error_exact':str(e),'projector_error':float(e),'primitive_rotations':sum(map(abs,w))}
 raise RuntimeError('no certified proposal at specified search limits')
def main():
 row=json.loads((P/'gqsp_results.json').read_text())['rows'][-1]
 initial=compile_vector([parse(s) for s in row['initial_vector']]); factors=[compile_vector([parse(s) for s in a]) for a in row['projector_vectors']]
 # Initial phase is physically irrelevant: vector error after phase alignment <= 2*projector distance.
 synth=2*(F(initial['projector_error_exact'])+sum(F(x['projector_error_exact']) for x in factors));base=rootup(2*F(row['delta_exact'])); total=base+synth
 assert total<F(1,1000)
 out={'alphabet':{'Z':'diag((3+4i)/5,(3-4i)/5)','Y':'[[3,-4],[4,3]]/5','inverses':True},'initial':initial,'factors':factors,'initial_and_basis_changes_rotation_count':initial['primitive_rotations']+2*sum(x['primitive_rotations'] for x in factors),'controlled_forward_walks':14,'unconditional_inverse_walks':7,'base_vector_bound':str(base),'native_control_error_exact':str(synth),'total_vector_bound_exact':str(total),'total_vector_bound':float(total),'scope':'exact fixed-alphabet ancilla-control certificate; walk oracles and actual hardware not synthesized or measured'}
 (P/'r03_native_qsp.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k not in ('initial','factors')})
if __name__=='__main__':main()
