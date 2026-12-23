// R05 conservative classification for ideal uniform words coupled to binary64.
// Compile with -O3 -std=c++17 -fno-fast-math -ffp-contract=off.
// The statistical interpretation assumes the supplied words are iid uniform;
// the reproducible mt19937_64 regression is not a source of certified entropy.
#include <cmath>
#include <cstdint>
#include <random>
#include <iostream>
#include <iomanip>
#include <limits>
#include <algorithm>
#include <cstdlib>
#include <cfenv>
#include <array>
using A3=std::array<double,3>;
constexpr double PI=3.1415926535897932384626433832795;
constexpr double LN2=0.693147180559945309417232121458;
constexpr double E=.9900498337491681, A=.0049750831254159735, B=2.491687458402679e-5, C=4.156270798660652e-8;
constexpr double SP=2.414407998877271e-5, CV=.007225149112084138, SV=.004192330262073284;
constexpr double P0=.5823642378687435,Q=6.865549545048330;
// Taylor in reduced angle, using only binary64 basic arithmetic.
void sc(double x,double &s,double &c){
 int j=(int)std::nearbyint(x*(2.0/PI)); double r=x-j*(PI/2.0),z=r*r;
 double st=r,ct=1.0; s=st;c=ct;
 for(int k=1;k<=9;k++){st*=(-z)/((2*k)*(2*k+1));ct*=(-z)/((2*k-1)*(2*k));s+=st;c+=ct;}
 double ss=s,cc=c;
 switch((j%4+4)%4){case 1:s=cc;c=-ss;break;case 2:s=-ss;c=-cc;break;case 3:s=-cc;c=ss;break;}
}
// Truncated at degree 41; |y|<=1/3 plus roundoff.
double log_series(double y){double z=y*y,t=y,sum=y;for(int k=1;k<=20;k++){t*=z;sum+=t/(2*k+1);}return 2*sum;}
struct Uniform {double u,d;};
Uniform uni(std::mt19937_64 &r){uint64_t hi=r(),lo=r();return {std::ldexp((double)hi,-64)+std::ldexp((double)lo,-128),std::ldexp((double)(~hi),-64)+std::ldexp((double)(~lo),-128)};}
bool normal_pair(std::mt19937_64 &r,double &z0,double &z1){
 auto u=uni(r);auto a=uni(r);if(u.u<0x1p-59||u.d<0x1p-59)return false;
 double l;if(u.u<=.5){int e;double m=std::frexp(u.u,&e);l=log_series((m-1)/(m+1))+e*LN2;}
 else l=log_series(-u.d/(2-u.d));
 if(!(l<0))return false;
 double rad=std::sqrt(-2*l),s,c;sc(2*PI*a.u,s,c);z0=rad*c;z1=rad*s;
 return std::isfinite(z0)&&std::isfinite(z1)&&std::abs(z0)<=10&&std::abs(z1)<=10;
}
A3 lap(const A3 &x){return {x[0]-x[1],2*x[1]-x[0]-x[2],x[2]-x[1]};}
int main(int argc,char **argv){
 static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53,"Requires IEEE binary64");
 if(std::fesetround(FE_TONEAREST)!=0)return 2;
 unsigned N=argc>1?std::stoul(argv[1]):8192;std::mt19937_64 r(202611290505ULL);unsigned guard=0,terminal=0,word=0;
 for(unsigned n=0;n<N;n++){
  A3 p{P0,P0,P0},v{0,0,0};bool bad=false;
  for(int j=0;j<3400;j++){
   A3 lp=lap(p),lv=lap(v),pn,vn;
   for(int k=0;k<3;k++){
    double s,c,z0,z1;sc(p[k],s,c);if(!normal_pair(r,z0,z1)){word++;bad=true;break;}
    double F=.55-s-.4*lp[k]+((j<400&&k==0)?2.3:0.0),G=-c*v[k]-.4*lv[k];
    pn[k]=p[k]+A*v[k]+B*F+C*G+SP*z0;
    vn[k]=E*v[k]+(1-E)*F+B*G+CV*z0+SV*z1;
   }
   if(bad)break;
   p=pn;v=vn;
   for(int k=0;k<3;k++)if(!std::isfinite(p[k])||!std::isfinite(v[k])||std::abs(p[k])>8.48||std::abs(v[k])>3.47){guard++;bad=true;break;}
   if(bad)break;
  }
  if(bad)continue;
  double r2=0;for(int k=0;k<3;k++){double x=p[k]-Q;r2+=x*x+.5*v[k]*v[k];}
  if(!(r2<.49))terminal++;
 }
 std::cout<<"{\"n\":"<<N<<",\"guard_flags\":"<<guard<<",\"terminal_flags\":"<<terminal<<",\"word_flags\":"<<word<<",\"union_flags\":"<<guard+terminal+word<<",\"seed\":202611290505,\"steps\":3400,\"binary64\":true}"<<std::endl;
}
