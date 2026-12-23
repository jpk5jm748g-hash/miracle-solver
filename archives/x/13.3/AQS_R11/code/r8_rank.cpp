// Exact finite-field rank certificates for all pairs; input from r8_verify.py.
#include <iostream>
#include <vector>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <omp.h>
using namespace std;
constexpr uint32_t P=32749;
uint32_t mul(uint32_t a,uint32_t b){return (a*b)%P;}
uint32_t power(uint32_t a,uint32_t n){uint32_t v=1;for(;n;n>>=1,a=mul(a,a))if(n&1)v=mul(v,a);return v;}
struct Result{int i,j,rank;uint32_t det;};
pair<int,uint32_t> rankdet(vector<uint32_t>& A,int m,int n){int r=0;uint32_t d=1;for(int j=0;j<n && r<m;j++){
 int p=r;while(p<m && A[p*n+j]==0)p++;if(p==m)continue;
 if(p!=r){for(int k=j;k<n;k++)swap(A[p*n+k],A[r*n+k]);d=P-d;}
 uint32_t piv=A[r*n+j];d=mul(d,piv);uint32_t inv=power(piv,P-2);
 for(int k=j+1;k<n;k++)A[r*n+k]=mul(A[r*n+k],inv);
 for(int i=r+1;i<m;i++){uint32_t f=A[i*n+j];if(!f)continue;uint32_t* row=&A[i*n];const uint32_t* pr=&A[r*n];
 // both factors <32749, product <2^30; constant modulus is optimized by compiler.
 for(int k=j+1;k<n;k++)row[k]=(row[k]+P-(f*pr[k])%P)%P;
 row[j]=0;}
 r++;
 }return {r,r==n?d:0};}
int main(){int M,N;if(!(cin>>M>>N))return 2;vector<array<uint32_t,15>> F(M*N);for(auto& f:F)for(auto& x:f)cin>>x;
 vector<Result> R;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)R.push_back({i,j,0,0});
 #pragma omp parallel for schedule(dynamic)
 for(int z=0;z<(int)R.size();z++) {auto &rr=R[z];vector<uint32_t>A(M*216);for(int m=0;m<M;m++){int k=0;const auto &u=F[m*N+rr.i],&v=F[m*N+rr.j];for(int a=0;a<15;a++)for(int b=0;b<15;b++)if(a>=3||b>=3)A[m*216+k++]=mul(u[a],v[b]);if(k!=216)abort();}auto [r,d]=rankdet(A,M,216);rr.rank=r;rr.det=d;}
 for(auto r:R)cout<<r.i<<','<<r.j<<','<<r.rank<<','<<r.det<<'\n';
 for(int i=0;i<N;i++){vector<uint32_t>A(M*12);for(int m=0;m<M;m++)for(int a=0;a<12;a++)A[m*12+a]=F[m*N+i][a+3];auto [r,d]=rankdet(A,M,12);cout<<i<<",-1,"<<r<<','<<d<<'\n';}
}
