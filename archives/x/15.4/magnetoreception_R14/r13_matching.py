"""Outward rounded exact arithmetic for common-mode coil errors plus differential mismatch."""
from r13_field import *
def axis_matching(r,sp,common,delta):
 G=Z;even={2:Z,4:Z};odd={1:F(0),3:F(0)};dmin=F(100)
 for u in off:
  for v in off:
   a=(r+u-common-delta,r+u+common+delta);z=(sp/2+v-common-delta,sp/2+v+common+delta);aa=sq(a);zz=sq(z);d2=add(aa,zz);d=sqrt(d2);dmin=min(dmin,d[0]);w=div(aa,powers(d,3));G=add(G,mul(e(2),w));t=sq(div(z,d))
   C2=mul(e(F(3,2)),sub(mul(e(5),t),ONE));C4=mul(e(F(15,8)),add(sub(mul(e(21),sq(t)),mul(e(14),t)),ONE))
   for l,C in [(2,C2),(4,C4)]:even[l]=add(even[l],mul(e(2),div(mul(w,C),powers(d,l))))
   # derivative of g_1=3 a^2 z/d^5 and g_3=5/2 a^2 z(4z^2-3a^2)/d^9
   da1=sub(div(mul(e(6),mul(a,z)),powers(d,5)),div(mul(e(15),mul(powers(a,3),z)),powers(d,7)))
   dz1=sub(div(mul(e(3),aa),powers(d,5)),div(mul(e(15),mul(aa,zz)),powers(d,7)))
   pol=sub(mul(e(4),zz),mul(e(3),aa));P=mul(mul(aa,z),pol)
   dPa=mul(mul(a,z),sub(mul(e(8),zz),mul(e(12),aa)));dPz=mul(aa,sub(mul(e(12),zz),mul(e(3),aa)))
   da3=mul(e(F(5,2)),sub(div(dPa,powers(d,9)),div(mul(e(9),mul(a,P)),powers(d,11))))
   dz3=mul(e(F(5,2)),sub(div(dPz,powers(d,9)),div(mul(e(9),mul(z,P)),powers(d,11))))
   for l,da,dz in [(1,da1,dz1),(3,da3,dz3)]:odd[l]+=delta*(absmax(da)+absmax(dz))
 co={l:absmax(div(x,G)) for l,x in even.items()};co.update({l:x/G[0] for l,x in odd.items()});s=F(1,100);q=s/dmin
 b=q**5*(21/(1-q)+F(13,2)*q/(1-q)**2+F(1,2)*q*(1+q)/(1-q)**3)+sum(co[l]*s**l for l in co)
 return b,co
if __name__=='__main__':
 f=json.load(open('r13_field.json'));ss=list(map(lambda x:F(str(x)),f['tuned_spacing_m']));rows=[]
 for cm,dm in [(25,1),(50,1),(50,2),(50,5),(100,2)]:
  bs=[axis_matching(r,sp,F(cm,10**6),F(dm,10**6)) for r,sp in zip(radii,ss)];n=sqrt(e(sum(b*b for b,c in bs)))[1]*130000/(1-F(6,1000));rows.append(dict(common_um=cm,mismatch_um=dm,upper_nT=float(n),upper_exact=fr(n),axis_relative_upper=[float(b) for b,c in bs],coeff_upper=[{str(k):float(v) for k,v in c.items()} for b,c in bs]));print(cm,dm,float(n),flush=True)
 Path('r13_matching.json').write_text(json.dumps(rows,indent=2)+'\n')
