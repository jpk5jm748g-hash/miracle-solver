// Parameterized fixed 192-bit arithmetic decoder. No RNG claimed.
// g++ -O3 -std=c++17 scheduler_r07.cpp -o scheduler_r07
#include <boost/multiprecision/cpp_int.hpp>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <string>
#include <chrono>
#include <filesystem>
#include <unistd.h>
using U=boost::multiprecision::uint256_t;using Q=uint64_t;
struct Bits{std::vector<unsigned char> a;Q pos=0,L;Bits(const char* f,Q len):L(len){std::ifstream s(f,std::ios::binary);if(!s)throw std::runtime_error("seed open");a.assign(std::istreambuf_iterator<char>(s),{});if(a.size()!=(L+7)/8||(L%8&&(a.back()>>(L%8))))throw std::runtime_error("seed size/padding");}unsigned get(){if(pos>=L)throw std::runtime_error("seed exhausted");Q i=pos++;return (a[i/8]>>(i%8))&1;}};
int main(int argc,char**argv){std::string tmp;try{if(argc!=7)throw std::runtime_error("usage: scheduler_r09 n L gamma_num gamma_den seed output");Q n=std::stoull(argv[1]),L=std::stoull(argv[2]),gn=std::stoull(argv[3]),gd=std::stoull(argv[4]);if(!n||n>1600000000||L<192||L>2*n+512||!gn||gn>=gd||gd>(1ull<<30))throw std::runtime_error("dimensions");Bits bits(argv[5],L);std::filesystem::path out(argv[6]);if(std::filesystem::exists(out))throw std::runtime_error("output exists");std::string pattern=out.string()+".private-XXXXXX";int fd=mkstemp(pattern.data());if(fd<0)throw std::runtime_error("temp open");tmp=pattern;close(fd);std::ofstream f(tmp,std::ios::binary);if(!f)throw std::runtime_error("output open");auto start=std::chrono::steady_clock::now();const U V=U(1)<<192,half=V>>1,quarter=V>>2;U l=0,h=V,v=0;for(int k=0;k<192;++k)v=(v<<1)|bits.get();std::array<Q,5> counts{};Q den=4*gd,base=4*(gd-gn);std::array<Q,6> cum{0,base,base+gn,base+2*gn,base+3*gn,den};std::array<U,6> e;std::vector<char> buf;buf.reserve(1<<20);
 for(Q i=0;i<n;++i){U w=h-l;if(w<=quarter||v<l||v>=h)throw std::runtime_error("invariant");e[0]=l;e[5]=h;for(int k=1;k<5;++k)e[k]=l+w*cum[k]/den;unsigned j=0;while(j<4&&v>=e[j+1])++j;l=e[j];h=e[j+1];if(l>=h)throw std::runtime_error("empty interval");while(true){U off;if(h<=half)off=0;else if(l>=half)off=half;else if(l>=quarter&&h<=3*quarter)off=quarter;else break;l=(l-off)<<1;h=(h-off)<<1;v=((v-off)<<1)|bits.get();}++counts[j];buf.push_back(char(j));if(buf.size()==(1<<20)){f.write(buf.data(),buf.size());buf.clear();if(!f)throw std::runtime_error("write");}}
 f.write(buf.data(),buf.size());f.close();if(!f)throw std::runtime_error("write");std::filesystem::create_hard_link(tmp,out);std::filesystem::remove(tmp);tmp.clear();std::cout<<"{\"n\":"<<n<<",\"consumed\":"<<bits.pos<<",\"counts\":[";for(int i=0;i<5;++i)std::cout<<(i?",":"")<<counts[i];std::cout<<"],\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";return 0;}catch(std::exception&e){if(!tmp.empty())std::filesystem::remove(tmp);std::cerr<<e.what()<<"\n";return 1;}}
