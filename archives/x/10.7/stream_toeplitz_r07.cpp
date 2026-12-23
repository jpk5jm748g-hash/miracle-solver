// R07 four-lane VPCLMUL base case; same exact R06 middle product. x86-64 AVX512F/VL, VPCLMUL.
// g++ -O3 -std=c++17 -mavx512f -mavx512vl -mvpclmulqdq -mpclmul -msse4.1 stream_toeplitz_r07.cpp -o mt_r07
// Diagnostic mode 'ones-fixture' is NOT the general extractor and must never
// be selected based on secret data in a production deployment.
#include <immintrin.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <cerrno>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/resource.h>
#include <unistd.h>
using U=uint64_t;using V=std::vector<U>;
U divup(U a,U b){return a/b+(a%b!=0);} U mask(U n){return n==64?~U(0):((U(1)<<n)-1);}
void need(bool b,const char* m){if(!b)throw std::runtime_error(m);}
void readall(int fd,void* buf,U n,U off){U done=0;while(done<n){auto k=pread(fd,(char*)buf+done,std::min<U>(n-done,1<<24),off+done);if(k<0&&errno==EINTR)continue;need(k>0,"short read");done+=k;}}
void writeall(int fd,const void* buf,U n){U done=0;while(done<n){auto k=write(fd,(const char*)buf+done,std::min<U>(n-done,1<<24));if(k<0&&errno==EINTR)continue;need(k>0,"short write");done+=k;}}
struct Reader{int fd=-1;U bits,nb;std::vector<unsigned char> buf;Reader(const char* p,U n):bits(n),nb(divup(n,8)){fd=open(p,O_RDONLY|O_NOFOLLOW);need(fd>=0,"input open");struct stat st{};need(!fstat(fd,&st)&&S_ISREG(st.st_mode)&&st.st_size>=0&&U(st.st_size)==nb,"input size/type");if(n%8){unsigned char c;readall(fd,&c,1,nb-1);need((c>>(n%8))==0,"input padding");}}
~Reader(){if(fd>=0)close(fd);} Reader(const Reader&)=delete;
void get(U start,U len,V& a,U words){need(start<=bits&&len<=bits-start&&len<=64*words,"read bounds");a.assign(words,0);if(!len)return;U off=start/8,sh=start%8,n=divup(sh+len,8);buf.assign(n+16,0);readall(fd,buf.data(),n,off);for(U j=0;j<divup(len,64);j++){U l,h;memcpy(&l,buf.data()+8*j,8);memcpy(&h,buf.data()+8*j+8,8);a[j]=sh?((l>>sh)|(h<<(64-sh))):l;}if(len%64)a[(len-1)/64]&=mask(len%64);}
};
struct Writer{std::string path,tmp,dir;int fd=-1;std::vector<unsigned char> buf;U pending=0,pbits=0,total=0;bool linked=false;Writer(const char* p):path(p){auto j=path.find_last_of('/');dir=j==std::string::npos?".":(j==0?"/":path.substr(0,j));tmp=dir+"/.qrng_r06_XXXXXX";fd=mkstemp(tmp.data());need(fd>=0,"output temp");buf.reserve(1<<20);}~Writer(){if(fd>=0)close(fd);if(!tmp.empty())unlink(tmp.c_str());}
void flush(){if(!buf.empty()){writeall(fd,buf.data(),buf.size());buf.clear();}}
void byte(unsigned char x){buf.push_back(x);if(buf.size()==(1<<20))flush();}
void append(U v,U n){need(n>0&&n<=64,"append width");total+=n;while(n){U take=std::min<U>(8-pbits,n);pending|=(v&mask(take))<<pbits;v>>=take;n-=take;pbits+=take;if(pbits==8){byte(pending);pending=0;pbits=0;}}}
void finish(U m){need(total==m,"output length");if(pbits)byte(pending);flush();need(!fsync(fd),"fsync output");need(!close(fd),"close output");fd=-1;need(!link(tmp.c_str(),path.c_str()),"output exists/no-clobber");linked=true;need(!unlink(tmp.c_str()),"unlink temporary");tmp.clear();int d=open(dir.c_str(),O_RDONLY|O_DIRECTORY);need(d>=0,"open directory after link");int e=fsync(d);close(d);need(!e,"directory sync after link");}
};
// Each output is the binary polynomial product of n 64-bit limbs. n is a power of two.
void mul(const U* a,const U* b,U* c,U n,U* work){if(n<=8){std::fill(c,c+2*n,0);for(U i=0;i<n;i++){U j=0;const auto aa=_mm512_set1_epi64(a[i]);for(;j+4<=n;j+=4){auto bv=_mm256_loadu_si256((const __m256i*)(b+j));auto bb=_mm512_maskz_expand_epi64(0x55,_mm512_castsi256_si512(bv));auto z=_mm512_clmulepi64_epi128(aa,bb,0);auto lo=_mm512_castsi512_si256(_mm512_maskz_compress_epi64(0x55,z));auto hi=_mm512_castsi512_si256(_mm512_maskz_compress_epi64(0xAA,z));auto p=(__m256i*)(c+i+j);_mm256_storeu_si256(p,_mm256_xor_si256(_mm256_loadu_si256(p),lo));p=(__m256i*)(c+i+j+1);_mm256_storeu_si256(p,_mm256_xor_si256(_mm256_loadu_si256(p),hi));}for(;j<n;j++){auto z=_mm_clmulepi64_si128(_mm_cvtsi64_si128(a[i]),_mm_cvtsi64_si128(b[j]),0);c[i+j]^=U(_mm_cvtsi128_si64(z));c[i+j+1]^=U(_mm_extract_epi64(z,1));}}return;}
 U h=n/2;mul(a,b,c,h,work);mul(a+h,b+h,c+n,h,work);U* ax=work;U* bx=work+h;U* z=work+n;for(U i=0;i<h;i++){ax[i]=a[i]^a[i+h];bx[i]=b[i]^b[i+h];}mul(ax,bx,z,h,work+2*n);for(U i=0;i<n;i++)z[i]^=c[i]^c[i+n];for(U i=0;i<n;i++)c[h+i]^=z[i];}
U at(const V& a,U bit){U w=bit/64,k=bit%64;U l=w<a.size()?a[w]:0,h=w+1<a.size()?a[w+1]:0;return k?((l>>k)|(h<<(64-k))):l;}
struct Report{U pairs=0,diags=0,limbs=0;};
Report dense(Reader& raw,Reader& seed,Writer& out,U N,U m,U B){U r=N-m,d=N-1,L=r-1,H=L+m,W=B/64,A=divup(r,B),C=divup(d,B);V a,b,z(2*W),work(4*W),acc(2*W),carry(W),y;Report rep;rep.limbs=12*W; // working-array count upper bound (excludes read buffers/writer)
 auto diag=[&](U k){std::fill(acc.begin(),acc.end(),0);++rep.diags;U first=k>=C?k-(C-1):0,last=std::min(k,A-1);if(first>last)return;for(U i=first;i<=last;i++){U j=k-i,aa=i*B,bb=j*B;raw.get(m+aa,std::min(B,r-aa),a,W);seed.get(bb,std::min(B,d-bb),b,W);mul(a.data(),b.data(),z.data(),W,work.data());for(U t=0;t<2*W;t++)acc[t]^=z[t];++rep.pairs;}};
 U k0=L/B,k1=(H-1)/B;if(k0){diag(k0-1);std::copy(acc.begin()+W,acc.end(),carry.begin());}
 for(U k=k0;k<=k1;k++){diag(k);for(U t=0;t<W;t++)acc[t]^=carry[t];std::copy(acc.begin()+W,acc.end(),carry.begin());U left=std::max(L,k*B),right=std::min(H,(k+1)*B),len=right-left;raw.get(left-L,len,y,divup(len,64));for(U j=0;j<len;j+=64)out.append(at(acc,left-k*B+j)^y[j/64],std::min<U>(64,len-j));}
 return rep;}
// Diagnostic only: full-dimension structured fixture whose raw suffix is all 1.
// Independent oracle in verify_r06.py uses periodic seed windows, not this recurrence.
Report ones(Reader& raw,Reader& seed,Writer& out,U N,U m,U B){U r=N-m,par=0;V a,b,y;for(U j=0;j<r;j+=B){U len=std::min(B,r-j);raw.get(m+j,len,a,divup(len,64));seed.get(j,len,b,divup(len,64));for(U k=0;k<len;k+=64){need(a[k/64]==mask(std::min<U>(64,len-k)),"not an all-one diagnostic suffix");par^=__builtin_parityll(b[k/64]);}}
 for(U i=0;i<m;i+=B){U len=std::min(B,m-i),l2=std::min(len,N-1-(r+i));raw.get(i,len,y,divup(len,64));seed.get(i,len,a,divup(len,64));seed.get(r+i,l2,b,divup(len,64));for(U k=0;k<len;k+=64){U z=a[k/64]^b[k/64],p=z;for(U s=1;s<64;s*=2)p^=p<<s;out.append(y[k/64]^(p<<1)^(par?~U(0):0),std::min<U>(64,len-k));par^=__builtin_parityll(z);}}
 return Report{};}
int main(int argc,char**argv){try{need(argc==8,"usage: mt_r06 dense N m B raw seed output");std::string mode=argv[1];U N=std::stoull(argv[2]),m=std::stoull(argv[3]),B=std::stoull(argv[4]);need(N<=1ull<<40&&m>0&&m<N&&B>=64&&B<=1ull<<28&&!(B&(B-1)),"invalid dimensions");auto t=std::chrono::steady_clock::now();Reader raw(argv[5],N),seed(argv[6],N-1);Writer out(argv[7]);Report rep;if(mode=="dense")rep=dense(raw,seed,out,N,m,B);else throw std::runtime_error("invalid mode");out.finish(m);struct rusage ru{};getrusage(RUSAGE_SELF,&ru);std::cout<<"{\"mode\":\""<<mode<<"\",\"N\":"<<N<<",\"m\":"<<m<<",\"B\":"<<B<<",\"pairs\":"<<rep.pairs<<",\"diagonals\":"<<rep.diags<<",\"working_limbs_bound\":"<<rep.limbs<<",\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()<<",\"maxrss_kib\":"<<ru.ru_maxrss<<"}\n";return 0;}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
