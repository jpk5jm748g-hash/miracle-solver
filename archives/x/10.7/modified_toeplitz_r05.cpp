// Exact packed modified Toeplitz reference. No physical entropy generation.
// g++ -std=c++17 -O3 modified_toeplitz_r05.cpp -lgmpxx -lgmp -o mt_r05
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cerrno>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/resource.h>
#include <unistd.h>
using U=uint64_t; using Bytes=std::vector<unsigned char>;
U bytes(U n){return n/8+(n%8!=0);}
U ceildiv(U n,U d){return n/d+(n%d!=0);}
unsigned bit(const Bytes& v,U i){return (v.at(i/8)>>(i%8))&1u;}
void flip(Bytes& v,U i){v.at(i/8)^=1u<<(i%8);}
Bytes readbits(const std::string& name,U n){
 int fd=open(name.c_str(),O_RDONLY|O_NOFOLLOW);if(fd<0)throw std::runtime_error("input open failed");
 try {struct stat st{};if(fstat(fd,&st)||!S_ISREG(st.st_mode)||st.st_size<0||U(st.st_size)!=bytes(n))throw std::runtime_error("invalid input length/type");
 Bytes v(bytes(n));U off=0;while(off<v.size()){ssize_t k=read(fd,v.data()+off,std::min<U>(v.size()-off,1<<24));if(k<0&&errno==EINTR)continue;if(k<=0)throw std::runtime_error("input read failed");off+=k;}
 if(n%8&&(v.back()>>(n%8)))throw std::runtime_error("nonzero padding");close(fd);return v;
 }catch(...){close(fd);throw;}
}
// Atomic no-clobber link of private 0600 temporary file; not secure erasure.
void publish(const std::string& path,const Bytes& v){
 auto pos=path.find_last_of('/');std::string dir=pos==std::string::npos?".":(pos==0?"/":path.substr(0,pos));
 std::string pattern=dir+"/.mt_r05_XXXXXX";std::vector<char> buf(pattern.begin(),pattern.end());buf.push_back(0);
 int fd=mkstemp(buf.data());if(fd<0)throw std::runtime_error("temporary output failed");bool linked=false;
 try{U off=0;while(off<v.size()){ssize_t k=write(fd,v.data()+off,std::min<U>(v.size()-off,1<<24));if(k<0&&errno==EINTR)continue;if(k<=0)throw std::runtime_error("write failed");off+=k;}
 if(fsync(fd))throw std::runtime_error("sync failed");if(close(fd)){fd=-1;throw std::runtime_error("close failed");}fd=-1;
 if(link(buf.data(),path.c_str()))throw std::runtime_error("no-clobber publication failed");linked=true;
 if(unlink(buf.data()))throw std::runtime_error("temporary unlink failed");int d=open(dir.c_str(),O_RDONLY|O_DIRECTORY);if(d<0)throw std::runtime_error("directory open failed after publication");int err=fsync(d);close(d);if(err)throw std::runtime_error("directory sync failed after publication");
 }catch(...){if(fd>=0)close(fd);unlink(buf.data());if(linked)std::cerr<<"publication may already exist; inspect status\n";throw;}
}
mpz_class expand(const Bytes& b,U start,U count,unsigned w){Bytes tmp(count*w,0);for(U j=0;j<count;++j)tmp[j*w]=bit(b,start+j);mpz_class z;mpz_import(z.get_mpz_t(),count,-1,w,-1,0,tmp.data());return z;}
struct Result{Bytes out;U pairs=0;};
Result hash(const Bytes& raw,const Bytes& seed,U n,U m,U B){
 U r=n-m,d=n-1,lo=r-1,hi=r-1+m;unsigned w=1;while((1ull<<(8*w))<=B)++w;
 Result ret{Bytes(bytes(m),0),0};for(U i=0;i<m;++i)if(bit(raw,i))flip(ret.out,i);
 U A=ceildiv(r,B), C=ceildiv(d,B);
 for(U i=0;i<A;++i){U a=i*B,al=std::min(B,r-a);mpz_class P=expand(raw,m+a,al,w);
 U maxextent=a+al+B-2;U jlo=lo>maxextent?ceildiv(lo-maxextent,B):0;
 if(a>=hi)continue;U jhi=std::min(C-1,(hi-1-a)/B);
 for(U j=jlo;j<=jhi;++j){U b=j*B,bl=std::min(B,d-b),base=a+b,end=base+al+bl-1;
 U left=std::max(base,lo),right=std::min(end,hi);if(left>=right)continue;
 mpz_class Q=expand(seed,b,bl,w),R=P*Q;Bytes tmp((al+bl-1)*w,0);size_t actual=0;mpz_export(tmp.data(),&actual,-1,w,-1,0,R.get_mpz_t());
 if(actual>al+bl-1)throw std::runtime_error("digit bound violated");for(U t=left;t<right;++t)if(tmp[(t-base)*w]&1)flip(ret.out,t-lo);++ret.pairs;
 }}return ret;
}
int main(int argc,char** argv){try{
 if(argc!=7)throw std::runtime_error("usage: mt_r05 N m B raw seed output");
 U n=std::stoull(argv[1]),m=std::stoull(argv[2]),B=std::stoull(argv[3]);if(!(0<m&&m<n&&B>0&&B<=1ull<<24&&n<=1ull<<40))throw std::runtime_error("invalid dimensions");
 auto start=std::chrono::steady_clock::now();auto x=readbits(argv[4],n),s=readbits(argv[5],n-1);auto ret=hash(x,s,n,m,B);publish(argv[6],ret.out);
 double secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();struct rusage ru{};getrusage(RUSAGE_SELF,&ru);
 std::cout<<"{\"n\":"<<n<<",\"m\":"<<m<<",\"B\":"<<B<<",\"pairs\":"<<ret.pairs<<",\"seconds\":"<<secs<<",\"maxrss_kib_linux\":"<<ru.ru_maxrss<<",\"gmp_version\":\""<<gmp_version<<"\"}\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
