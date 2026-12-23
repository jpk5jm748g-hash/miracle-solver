// QTUR R08: standalone binary64 interval dual certificate. No external solver.
// Build: g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math certify_dual_r08.cpp -o /tmp/qtur_dual
#include <array>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cstdint>
#include <cfenv>
#include <fstream>
#include <iomanip>
using namespace std;
static double dn(double a){return nextafter(a,-INFINITY);} static double up(double a){return nextafter(a,INFINITY);}
struct I{double a,b; I(double x=0):a(x),b(x){} I(double x,double y):a(x),b(y){assert(x<=y);} };
I D(double v){return I(dn(v),up(v));} // decimal literal enclosure
I operator+(I x,I y){return {dn(x.a+y.a),up(x.b+y.b)};} I operator-(I x){return {-x.b,-x.a};} I operator-(I x,I y){return x+(-y);}
I operator*(I x,I y){double a=x.a*y.a,b=x.a*y.b,c=x.b*y.a,d=x.b*y.b;return {dn(min({a,b,c,d})),up(max({a,b,c,d}))};}
I inv(I x){assert(x.a>0||x.b<0);return {dn(1/x.b),up(1/x.a)};} I operator/(I x,I y){return x*inv(y);} 
I sq(I x){double a=x.a*x.a,b=x.b*x.b;return {x.a<=0&&x.b>=0?0:dn(min(a,b)),up(max(a,b))};}
I powi(I x,unsigned n){I r=1;while(n){if(n&1)r=r*x;n>>=1;if(n)x=sq(x);}return r;}
const I PI(3.141592653589793,3.141592653589794);
// Taylor with explicit conservative remainder on point inputs in [0,1.61].
I sinp(double v){I x=v,z=sq(x),t=x,s=t;for(int k=1;k<=16;k++){t=-t*z/I((2*k)*(2*k+1));s=s+t;}return s+I(-1e-27,1e-27);}
I cosp(double v){I x=v,z=sq(x),t=1,s=t;for(int k=1;k<=16;k++){t=-t*z/I((2*k-1)*(2*k));s=s+t;}return s+I(-1e-27,1e-27);}
I sini(I x){assert(x.a>=0&&x.b<=1.61);I a=sinp(x.a),b=sinp(x.b);return {min(a.a,b.a),(x.a<=PI.b/2&&x.b>=PI.a/2)?1:max(a.b,b.b)};}
I cosi(I x){assert(x.a>=0&&x.b<=1.61);return {cosp(x.b).a,cosp(x.a).b};}
// exp(-v), 0<=v<=8.01; exp(v/16) series, positive omitted tail <1e-25.
I enp(double v){assert(v>=0&&v<=8.01);I x=I(v)/16,t=1,s=t;for(int k=1;k<=22;k++){t=t*x/I(k);s=s+t;}return inv(powi(s+I(0,1e-25),16));}
I eni(I x){return {enp(x.b).a,enp(x.a).b};}
I logred(I z){I u=(z-1)/(z+1),v=sq(u),t=u,s=t;for(int k=1;k<=23;k++){t=t*v;s=s+t/I(2*k+1);}return 2*s+I(-1e-22,1e-22);}
I logp(double v){assert(v>0);int k;double z=frexp(v,&k)*2;return logred(I(z))+I(k-1)*logred(I(2));}
I logi(I x){return {logp(x.a).a,logp(x.b).b};}
template<int n> struct J{I v;array<I,n> d{}; J(I x=I(0)):v(x){} J(double x):v(x){} static J var(I v,int i){J x(v);if(i<n)x.d[i]=1;return x;}};
template<int n> J<n> operator+(J<n>x,J<n>y){J<n> r(x.v+y.v);for(int i=0;i<n;i++)r.d[i]=x.d[i]+y.d[i];return r;}
template<int n> J<n> operator-(J<n>x){J<n> r(-x.v);for(int i=0;i<n;i++)r.d[i]=-x.d[i];return r;}
template<int n> J<n> operator-(J<n>x,J<n>y){return x+(-y);}
template<int n> J<n> operator*(J<n>x,J<n>y){J<n> r(x.v*y.v);for(int i=0;i<n;i++)r.d[i]=x.d[i]*y.v+x.v*y.d[i];return r;}
template<int n> J<n> fn(J<n>x,I v,I d){J<n> r(v);for(int i=0;i<n;i++)r.d[i]=d*x.d[i];return r;}
template<int n> J<n> operator/(J<n>x,J<n>y){I t=inv(y.v);return x*fn(y,t,-sq(t));}
#define OP(o) template<int n> J<n> operator o(J<n>x,double y){return x o J<n>(y);} template<int n> J<n> operator o(double x,J<n>y){return J<n>(x) o y;}
OP(+) OP(-) OP(*) OP(/)
#undef OP
template<int n> J<n> ss(J<n>x){return fn(x,sq(sini(x.v)),2*sini(x.v)*cosi(x.v));}
template<int n> J<n> sq(J<n>x){return fn(x,sq(x.v),2*x.v);}
template<int n> J<n> en(J<n>x){I v=eni(x.v);return fn(x,v,-v);}
template<int n> J<n> lg(J<n>x){return fn(x,logi(x.v),inv(x.v));}
template<int n> J<n> pw(J<n>x,unsigned k){return fn(x,powi(x.v,k),I(k)*powi(x.v,k-1));}
const I PH=I(1)/(1+inv(enp(.5))), PC=I(1)/(1+inv(enp(2)));
const int h[4]={0,0,1,1},c[4]={0,1,0,1},sw[4]={0,2,1,3},t[3]={0,1,-1};
// Two positive renewal terms for the readout-noise lower envelope. Heat: two terms.
template<int n> J<n> objective(array<I,4> X){using T=J<n>; T x=T::var(X[0],0),y=T::var(X[1],1),e=T::var(X[2],2),w=T::var(X[3],3);
 T s=ss(x),a=en(y),r=1-a,l=ss(w),ph(PH),pc(PC),dd=ph-pc;
 T d=r*dd/(r+2*a*s),b=ph+pc-2*ph*pc-dd*(dd-d)/(1+a),mu=s*d,A=s*b;
 T v=A-sq(mu),C=s*a*(s*(b-sq(d))-2*v),lam=a*(1-2*s);
 // finite-N variance per cycle
 T Vn=v+2*C*(99-100*lam+pw(lam,100))/(100*sq(1-lam));
 T E=T(D(.02))*lg((1-2*e)/e),k=1-3*e;
 T B[4][4];for(int i=0;i<4;i++){T hp=a*h[i]+r*ph,cp=a*c[i]+r*pc;for(int j=0;j<4;j++)B[i][j]=(h[j]?hp:1-hp)*(c[j]?cp:1-cp);}
 T A2=2*A-sq(s)*((b+d)/2*(B[1][2]+2*B[1][1])+(b-d)/2*(B[2][1]+2*B[2][2]));
 T heat=E*k*sq(1-l)*(A+l*A2);
 T time=x+y+T(D(.2)+4*PI/30)+E+(T(PI/2)-w)/5;
 T P=(mu-heat-T(D(.005)))/time;
 T pi[4]; T mh=(ph+pc+d)/2,mc=(ph+pc-d)/2,xy=(mh+mc-b)/2;pi[0]=1-mh-mc+xy;pi[1]=mc-xy;pi[2]=mh-xy;pi[3]=xy;
 T q[3]={1-2*e,e,e}; using R=array<array<T,3>,4>;
 R p0{},p1{},p2{};for(int i=0;i<4;i++)for(int j=0;j<3;j++)p0[i][j]=pi[i]*q[j];
 auto step=[&](const R& p){R out{};for(int i=0;i<4;i++)for(int z=0;z<3;z++)for(int j=0;j<(i==sw[i]?1:2);j++) {int ii=j?sw[i]:i;T pp=(i==sw[i]?T(1):j?s:1-s)*p[i][z];int zz=(z+h[i]-h[ii]+3)%3;for(int k=0;k<4;k++)out[k][zz]=out[k][zz]+pp*B[ii][k];}return out;};
 p1=step(p0);p2=step(p1);
 T al=(1-l)*k,den=pw(al,3)+pw(l,3),noise=0;
 for(int rr=0;rr<3;rr++){
  T f[3],vv[3];for(int i=0;i<3;i++)f[i]=rr==0?T(t[i])/(al+l):(sq(al)*t[i]-al*l*t[(i+rr)%3]+sq(l)*t[(i+2*rr)%3])/den;
  for(int j=0;j<3;j++){
    T z[3];for(int m=0;m<3;m++)z[m]=(1-l)*q[(m-j+3)%3]+l*(m==(rr+j)%3);
    vv[j]=0;for(int m=0;m<3;m++)for(int mm=m+1;mm<3;mm++)vv[j]=vv[j]+z[m]*z[mm]*sq(f[m]-f[mm]);
  }
  for(int i=0;i<4;i++)noise=noise+(1-l)*(p1[i][rr]+l*p2[i][rr])*(i==sw[i]?vv[0]:(1-s)*vv[0]+s*vv[(h[i]-h[sw[i]]+3)%3]);
 }
 return P+T(D(.0570845))*(T(6.25)*sq(mu)-Vn-noise);
}
struct Box{array<I,4> x;};
int main(int argc,char**argv){assert(numeric_limits<double>::is_iec559&&fegetround()==FE_TONEAREST);
 if(argc==2&&string(argv[1])=="points"){double a,b,c,d;while(scanf("%lf%lf%lf%lf",&a,&b,&c,&d)==4){auto v=objective<0>({I(a),I(b),I(c),I(d)}).v;printf("%.17g %.17g\n",v.a,v.b);}return 0;}
 const double target=dn(argc>1?atof(argv[1]):.03443480);const double cap=argc>2?atof(argv[2]):300000;const bool full_reset=argc>3; const array<I,4> dom={I(dn(.1),up(1.6)),I(dn(.1),8),I(dn(.00004539),up(.01)),full_reset?I(0):I(0,up(.14158))};
 const array<double,4> weights={1,.5,50,4};
 vector<Box> stack{{dom}};long n=0,nv=0,ng=0,nm=0;size_t maxq=1; double bestub=-INFINITY;
 while(!stack.empty()){
  auto X=stack.back().x;stack.pop_back();n++;
  if(n%1000==0){fprintf(stderr,"boxes %ld queue %zu cuts %ld %ld %ld\n",n,stack.size(),nv,ng,nm);fflush(stderr);}
  if(n>cap){fprintf(stderr,"BOX LIMIT: no global certificate\n");return 2;}
  // Avoid denominator dependency: r+2as etc are positive by the domain, but
  // interval 1-lam can cross zero only on an excessively wide box. lam<=exp(-.1)<1.
  auto v=objective<0>(X).v;
  if(v.b<target){nv++;bestub=max(bestub,v.b);continue;}
  auto j=objective<4>(X);
  bool excluded=false;for(int i=0;i<4;i++)if((j.d[i].a>0&&X[i].b<dom[i].b)||(j.d[i].b<0&&X[i].a>dom[i].a)){excluded=true;break;}
  if(excluded){ng++;continue;}
  array<I,4> mid;for(int i=0;i<4;i++)mid[i]=X[i].a+(X[i].b-X[i].a)/2;
  I mv=objective<0>(mid).v;for(int i=0;i<4;i++)mv=mv+j.d[i]*(X[i]-mid[i]);
  if(mv.b<target){nm++;bestub=max(bestub,mv.b);continue;}
  int k=0;for(int i=1;i<4;i++)if(weights[i]*(X[i].b-X[i].a)>weights[k]*(X[k].b-X[k].a))k=i;
  if(mid[k].a<=X[k].a||mid[k].a>=X[k].b){fprintf(stderr,"resolution limit\n");return 3;}
  auto L=X,R=X;L[k].b=mid[k].a;R[k].a=mid[k].a;stack.push_back({L});stack.push_back({R});maxq=max(maxq,stack.size());
 }
 // All global maxima survive gradient pruning, so the objective maximum is < target.
 printf("{\"status\":\"PASS\",\"boxes\":%ld,\"direct\":%ld,\"gradient\":%ld,\"mean_value\":%ld,\"max_queue\":%zu,\"largest_value_cut\":%.17g,\"dual_upper_binary64\":%.17g}\n",n,nv,ng,nm,maxq,bestub,target);
}
