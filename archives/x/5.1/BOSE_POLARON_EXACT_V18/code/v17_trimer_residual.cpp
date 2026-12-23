// Outward-rounded Gaussian residual integrals, in the inherited V11 basis.
// Compile with -O2 -fno-fast-math -ffp-contract=off. Trust: binary long double
// elementary arithmetic, nearest rounding; sqrt interval checked by squaring.
#include <cmath>
#include <limits>
#include <vector>
#include <iostream>
#include <iomanip>
#include <cassert>
#include <algorithm>
#include <cstdlib>
#include <cfenv>
using ld=long double; using ll=long long;
const ld inf=std::numeric_limits<ld>::infinity();
ld dn(ld x){return std::nextafter(x,-inf);} ld up(ld x){return std::nextafter(x,inf);}
struct I{ld l,h; I(ld x=0):l(x),h(x){} I(ld a,ld b):l(a),h(b){assert(a<=b);} };
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){ld p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;return {dn(std::min({p,q,r,s})),up(std::max({p,q,r,s}))};}
I operator/(I a,I b){assert(b.l>0);return a*I(dn(1/b.h),up(1/b.l));}
I sqrti(I x){assert(x.l>0);ld a=dn(sqrtl(x.l)),b=up(sqrtl(x.h));while(up(a*a)>x.l)a=dn(a);while(dn(b*b)<x.h)b=up(b);return {a,b};}
struct Mat{ll x,y,z;}; Mat operator+(Mat a,Mat b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
constexpr ll D=20000000;
const I d2((ld)D*D),fden(2*(ld)D*D);
const I E=I(-1)/I(2500); // -0.0004
const I lambda=I(134027255)/I(100000000),u=I(1)/I(1000);
struct Trial{Mat a;ll c;I f00,f01,f11,t;};
struct IntData{I s,xx,xy,yy;};
IntData dat(Mat a){ll det=a.x*a.z-a.y*a.y;assert(det>0);I d((ld)det);I v=d2/d;I s=v*sqrti(v);I scale=I(D)/d;return {s,I(a.z)*scale,I(-a.y)*scale,I(a.x)*scale};}
I mean(const Trial &a,const IntData &d){return a.t-I(3)*(a.f00*d.xx+I(2)*a.f01*d.xy+a.f11*d.yy);}
struct Pr{I a,b,c,d;};
Pr prod(const Trial &a,const IntData &d){return {a.f00*d.xx+a.f01*d.xy,a.f00*d.xy+a.f01*d.yy,a.f01*d.xx+a.f11*d.xy,a.f01*d.xy+a.f11*d.yy};}
I trprod(Pr a,Pr b){return a.a*b.a+a.b*b.c+a.c*b.b+a.d*b.d;}
int main(){static_assert(std::numeric_limits<ld>::digits>=64);assert(std::fegetround()==FE_TONEAREST);std::cout<<std::setprecision(23);
 std::vector<Trial> t;ll a,b,d,c;
 while(std::cin>>a>>b>>d>>c){assert(a>0&&d>0&&a*d>b*b);assert(std::max({llabs(a),llabs(b),llabs(d)})<=100000000);t.push_back({{a,b,d},c,I(2*(a*a+a*b+b*b))/fden,I(2*a*b+a*d+b*b+2*b*d)/fden,I(2*(b*b+b*d+d*d))/fden,I(3*(a+b+d))/I(D)-E});}
 assert(t.size()==2430);Mat P[3]={{D,0,0},{0,0,D},{D,-D,D}};I v[3]={I(0)-lambda,I(0)-lambda,u};std::vector<I> rowsS,rowsR;
 for(size_t i=0;i<t.size();++i){I ss(0),rr(0);auto A=t[i];for(size_t j=0;j<=i;++j){auto B=t[j];Mat ab=A.a+B.a;auto d=dat(ab);I w=I(A.c)*I(B.c)*I(i==j?1:2);ss=ss+d.s*w;
 I r=d.s*(mean(A,d)*mean(B,d)+I(6)*trprod(prod(A,d),prod(B,d)));
 for(int k=0;k<3;++k){auto h=dat(ab+P[k]);r=r+h.s*v[k]*(mean(A,h)+mean(B,h));for(int l=0;l<=k;++l){auto s=dat(ab+P[k]+P[l]).s;r=r+s*v[k]*v[l]*I(k==l?1:2);}}
 rr=rr+w*r;
 }rowsS.push_back(ss);rowsR.push_back(rr);if(i%500==0)std::cerr<<"row "<<i<<"\n";}
 auto reduce=[](std::vector<I> a){while(a.size()>1){std::vector<I>b;for(size_t i=0;i<a.size();i+=2)b.push_back(i+1<a.size()?a[i]+a[i+1]:a[i]);a.swap(b);}return a[0];};auto sn=reduce(rowsS),rn=reduce(rowsR);assert(sn.l>0&&rn.l>0);I r2=rn/sn;auto delta=sqrti(r2);std::cout<<"norm "<<sn.l<<" "<<sn.h<<"\nresidual_squared "<<r2.l<<" "<<r2.h<<"\nresidual "<<delta.l<<" "<<delta.h<<"\n";assert(delta.h<(I(34)/I(100000)).l);std::cout<<"PASS: distance to spectrum < 0.00034, center -0.0004\n";
}
