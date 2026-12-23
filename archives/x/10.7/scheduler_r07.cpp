// Fixed 192-bit arithmetic decoder, R07 gamma=93/2000. No RNG claimed.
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
int main(int argc,char**argv){std::string tmp;try{if(argc!=5)throw std::runtime_error("usage: scheduler_r07 n L seed output");Q n=std::stoull(argv[1]),L=std::stoull(argv[2]);if(!n||n>100000000||L<192||L>36751983)throw std::runtime_error("dimensions");Bits bits(argv[3],L);std::filesystem::path out(argv[4]);if(std::filesystem::exists(out))throw std::runtime_error("output exists");std::string pattern=out.string()+".private-XXXXXX";int fd=mkstemp(pattern.data());if(fd<0)throw std::runtime_error("temp open");tmp=pattern;close(fd);std::ofstream f(tmp,std::ios::binary);if(!f)throw std::runtime_error("output open");auto start=std::chrono::steady_clock::now();const U V=U(1)<<192,half=V>>1,quarter=V>>2;U l=0,h=V,v=0;for(int k=0;k<192;++k)v=(v<<1)|bits.get();std::array<Q,5> counts{};std::array<unsigned,6> cum{0,7628,7721,7814,7907,8000};std::array<U,6> e;std::vector<char> buf;buf.reserve(1<<20);
 for(Q i=0;i<n;++i){U w=h-l;if(w<=quarter||v<l||v>=h)throw std::runtime_error("invariant");e[0]=l;e[5]=h;for(int k=1;k<5;++k)e[k]=l+w*cum[k]/8000;unsigned j=0;while(j<4&&v>=e[j+1])++j;l=e[j];h=e[j+1];if(l>=h)throw std::runtime_error("empty interval");while(true){U off;if(h<=half)off=0;else if(l>=half)off=half;else if(l>=quarter&&h<=3*quarter)off=quarter;else break;l=(l-off)<<1;h=(h-off)<<1;v=((v-off)<<1)|bits.get();}++counts[j];buf.push_back(char(j));if(buf.size()==(1<<20)){f.write(buf.data(),buf.size());buf.clear();if(!f)throw std::runtime_error("write");}}
 f.write(buf.data(),buf.size());f.close();if(!f)throw std::runtime_error("write");std::filesystem::create_hard_link(tmp,out);std::filesystem::remove(tmp);tmp.clear();std::cout<<"{\"n\":"<<n<<",\"consumed\":"<<bits.pos<<",\"counts\":[";for(int i=0;i<5;++i)std::cout<<(i?",":"")<<counts[i];std::cout<<"],\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";return 0;}catch(std::exception&e){if(!tmp.empty())std::filesystem::remove(tmp);std::cerr<<e.what()<<"\n";return 1;}}
