// QRNG R04: exact GF(2^192) arithmetic; no randomness certification from fixtures.
// g++ -std=c++17 -O3 -mpclmul -msse2 fast_field_r04.cpp -o fast_field_r04
#include <immintrin.h>
#include <array>
#include <vector>
#include <cstdint>
#include <iostream>
#include <chrono>
#include <stdexcept>
#include <random>
#include <algorithm>
#include <fstream>
#include <string>
#include <limits>
using U=uint64_t;
struct F { std::array<U,3> a{}; bool operator==(const F& b)const{return a==b.a;} bool zero()const{return !(a[0]|a[1]|a[2]);}};
F operator^(F a,const F& b){for(int i=0;i<3;i++)a.a[i]^=b.a[i];return a;}
F& operator^=(F& a,const F& b){return a=a^b;}
F one(){return F{{1,0,0}};}
F mul(F a,F b){ // polynomial basis, modulus z^192+z^7+z^2+z+1
 U v[6]={};
 for(int i=0;i<3;i++)for(int j=0;j<3;j++){
  auto p=_mm_clmulepi64_si128(_mm_set_epi64x(0,a.a[i]),_mm_set_epi64x(0,b.a[j]),0);
  v[i+j]^=(U)_mm_cvtsi128_si64(p);v[i+j+1]^=(U)_mm_cvtsi128_si64(_mm_srli_si128(p,8));
 }
 // high word times 0x87. Descending reduction includes spill to word 3.
 for(int i=5;i>=3;i--){auto p=_mm_clmulepi64_si128(_mm_set_epi64x(0,v[i]),_mm_set_epi64x(0,0x87),0);
 v[i-3]^=(U)_mm_cvtsi128_si64(p);v[i-2]^=(U)_mm_cvtsi128_si64(_mm_srli_si128(p,8));}
 return F{{v[0],v[1],v[2]}};
}
F slow(F a,F b){F c{};for(int i=0;i<192;i++){if((b.a[i/64]>>(i%64))&1)c^=a;U top=a.a[2]>>63;a.a[2]=(a.a[2]<<1)|(a.a[1]>>63);a.a[1]=(a.a[1]<<1)|(a.a[0]>>63);a.a[0]<<=1;if(top)a.a[0]^=0x87;}return c;}
using P=std::vector<F>;
void trim(P& a){while(!a.empty()&&a.back().zero())a.pop_back();}
void xadd(P& a,const P& b,size_t offset=0){if(a.size()<offset+b.size())a.resize(offset+b.size());for(size_t i=0;i<b.size();i++)a[offset+i]^=b[i];}
P part(const P& a,size_t lo,size_t hi){lo=std::min(lo,a.size());hi=std::min(hi,a.size());return P(a.begin()+lo,a.begin()+hi);}
P school(const P&a,const P&b){if(a.empty()||b.empty())return {};P c(a.size()+b.size()-1);for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++)c[i+j]^=mul(a[i],b[j]);trim(c);return c;}
P product(const P&a,const P&b){if(a.empty()||b.empty())return {};if(std::min(a.size(),b.size())<=32)return school(a,b);size_t h=std::max(a.size(),b.size())/2;
 P al=part(a,0,h),ah=part(a,h,a.size()),bl=part(b,0,h),bh=part(b,h,b.size());P z0=product(al,bl),z2=product(ah,bh);xadd(al,ah);xadd(bl,bh);P z1=product(al,bl);xadd(z1,z0);xadd(z1,z2);P c=z0;xadd(c,z1,h);xadd(c,z2,2*h);trim(c);return c;}
P trunc(P a,size_t n){if(a.size()>n)a.resize(n);trim(a);return a;}
P reverse_fixed(P a,size_t n){a.resize(n);std::reverse(a.begin(),a.end());trim(a);return a;}
P inverse_unit(const P& b,size_t k){if(k==0)return {};if(b.empty()||!(b[0]==one()))throw std::runtime_error("constant must be 1");P u{one()};size_t n=1;while(n<k){n=std::min(2*n,k); // in characteristic 2, u'=b u^2; b u'= (b u)^2 = 1 mod x^(2 previous)
 P sq(2*u.size()-1);for(size_t j=0;j<u.size();j++)sq[2*j]=mul(u[j],u[j]);u=trunc(product(trunc(b,n),sq),n);}return u;}
P rem_slow(P a,const P&b){if(b.empty()||!(b.back()==one()))throw std::runtime_error("nonmonic");trim(a);while(a.size()>=b.size()){F v=a.back();size_t h=a.size()-b.size();for(size_t j=0;j<b.size();j++)a[h+j]^=mul(v,b[j]);trim(a);}return a;}
P remainder(P a,const P&b){if(b.empty()||!(b.back()==one()))throw std::runtime_error("nonmonic");trim(a);if(a.size()<b.size())return a;size_t k=a.size()-b.size()+1;if(k<=32||b.size()<=32)return rem_slow(a,b);
 P rev=reverse_fixed(b,b.size());P ar=trunc(reverse_fixed(a,a.size()),k);P q=reverse_fixed(trunc(product(ar,inverse_unit(rev,k)),k),k);xadd(a,product(b,q));trim(a);if(a.size()>=b.size())throw std::runtime_error("bad remainder");return a;}
F horner(const P&p,F x){F z{};for(auto i=p.rbegin();i!=p.rend();++i)z=mul(z,x)^*i;return z;}
struct Tree{size_t n;P p;std::vector<Tree> child;};
Tree build(const P& x,size_t l,size_t r){if(r-l==1)return {1,P{x[l],one()},{}};size_t h=(l+r)/2;Tree a=build(x,l,h),b=build(x,h,r);P p=product(a.p,b.p);return {r-l,std::move(p),{std::move(a),std::move(b)}};}
void eval(const Tree&t,const P&p,P&out){P r=remainder(p,t.p);if(t.n==1){out.push_back(r.empty()?F{}:r[0]);return;}for(auto&c:t.child)eval(c,r,out);}
P multipoint(const P&p,const P&x){if(x.empty())return {};auto t=build(x,0,x.size());P o; o.reserve(x.size());eval(t,p,o);return o;}
std::mt19937_64 rng(403);F fixture(){return F{{rng(),rng(),rng()}};}
P fixturep(size_t n){P p(n);for(auto&x:p)x=fixture();return p;}
void check(bool b){if(!b)throw std::runtime_error("check failed");}
int benchmark(){for(int i=0;i<20000;i++){F a=fixture(),b=fixture();check(mul(a,b)==slow(a,b));}for(int i=0;i<40;i++){P a=fixturep(33+i*3),b=fixturep(37+i);check(product(a,b)==school(a,b));b.back()=one();check(remainder(a,b)==rem_slow(a,b));}
 std::cout<<"{\"field_crosschecks\":20000,\"poly_product_checks\":40,\"remainder_checks\":40,\"benchmarks\":[";
 bool first=true;for(size_t n:{256,1024,4096,8192}){P p=fixturep(n),points=fixturep(n);points[0]=F{};points[1]=points[2];auto t=std::chrono::steady_clock::now();auto a=multipoint(p,points);double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();t=std::chrono::steady_clock::now();for(size_t i=0;i<n;i++)check(a[i]==horner(p,points[i]));double hs=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();if(!first)std::cout<<',';first=false;std::cout<<"{\"coefficients\":"<<n<<",\"points\":"<<n<<",\"multipoint_s\":"<<sec<<",\"horner_s\":"<<hs<<",\"full_crosscheck\":true}"<<std::flush;}
 std::cout<<"]}\n";return 0;}

// File-backed exact Trevisan evaluation. Raw and seed bytes are LSB-first.
U file_size(std::ifstream& f){f.seekg(0,std::ios::end);auto z=f.tellg();if(z<0)throw std::runtime_error("file size");f.seekg(0);return U(z);}
void read_at(std::ifstream& f,U offset,char* buf,size_t n){f.clear();f.seekg(offset);if(n&&!f.read(buf,n))throw std::runtime_error("short input");}
U gf9(U a,U b){U z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&512)a^=529;}return z;}
std::vector<std::pair<U,int>> design(U m){std::vector<std::pair<U,int>> out;while(m){U cap=512,best=0;int d=0,bd=0;for(;;d++){U c=std::min({cap,m,1+(m>>d)});if(c>best){best=c;bd=d;}if(cap>=m)break;cap*=512;}out.push_back({best,bd});m-=best;}return out;}
F local_seed(const std::vector<unsigned char>&seed,U j,int d,int start){std::array<U,4> c{};for(int k=0;k<=d;k++){c[k]=j%512;j/=512;}F a{};for(int i=0;i<192;i++){U x=start+i,y=0;for(int k=d;k>=0;k--)y=gf9(y,x)^c[k];U pos=512*x+y;a.a[i/64]|=U((seed[pos/8]>>(pos%8))&1)<<(i%64);}return a;}
P read_coeff(std::ifstream& raw,U bits,U start,U n){U byte_count=(bits+7)/8,off=24*start;U nr=std::min(24*n,byte_count-off);std::vector<unsigned char> v(24*n,0);read_at(raw,off,reinterpret_cast<char*>(v.data()),nr);P p(n);for(U i=0;i<n;i++)for(int j=0;j<24;j++)p[i].a[j/8]|=U(v[24*i+j])<<(8*(j%8));return p;}
P reduce_file(std::ifstream& raw,U bits,const P& modulus,U B){U count=(bits+191)/192;P r;for(U end=count;end>0;){U start=end>B?end-B:0, k=end-start;P p=read_coeff(raw,bits,start,k);xadd(p,r,k);r=remainder(std::move(p),modulus);end=start;}return r;}
int extract_file(const std::string& rawname,const std::string& seedname,const std::string& outname,U bits,U m,U B){if(bits<1||bits>20000000000ULL||m<1||m>6263154593ULL||B<1||B>(1ULL<<24))throw std::runtime_error("unsupported length");if(rawname==outname||seedname==outname)throw std::runtime_error("output must be distinct");std::ifstream raw(rawname,std::ios::binary),seed(seedname,std::ios::binary);auto gs=design(m);if(!raw||!seed||file_size(raw)!=(bits+7)/8||file_size(seed)!=gs.size()*32768ULL)throw std::runtime_error("file length mismatch");if(bits%8){unsigned char v;read_at(raw,(bits-1)/8,reinterpret_cast<char*>(&v),1);if(v>>(bits%8))throw std::runtime_error("nonzero padding");}
 std::ofstream out(outname,std::ios::binary|std::ios::trunc);if(!out)throw std::runtime_error("output unavailable");unsigned char v=0;U nout=0;std::vector<unsigned char>s(32768);
 for(U g=0;g<gs.size();g++){auto [size,d]=gs[g];read_at(seed,g*32768,reinterpret_cast<char*>(s.data()),s.size());for(U j=0;j<size;){U b=std::min(B,size-j);P points(b),masks(b);for(U k=0;k<b;k++){points[k]=local_seed(s,j+k,d,0);masks[k]=local_seed(s,j+k,d,192);}Tree t=build(points,0,b);P vals;vals.reserve(b);P rem=reduce_file(raw,bits,t.p,B);eval(t,rem,vals);for(U k=0;k<b;k++){int bit=0;for(int l=0;l<3;l++)bit^=__builtin_parityll(vals[k].a[l]&masks[k].a[l]);v|=bit<<(nout%8);nout++;if(nout%8==0){out.put(char(v));v=0;}}j+=b;}}
 if(nout%8)out.put(char(v));out.close();if(!out||nout!=m)throw std::runtime_error("output failed");return 0;}
int main(int argc,char**argv){try{if(argc==1)return benchmark();if(argc==8&&std::string(argv[1])=="extract")return extract_file(argv[2],argv[3],argv[4],std::stoull(argv[5]),std::stoull(argv[6]),std::stoull(argv[7]));throw std::runtime_error("usage: fast_field_r04 [extract RAW SEED OUT RAW_BITS OUTPUT_BITS BATCH]");}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
