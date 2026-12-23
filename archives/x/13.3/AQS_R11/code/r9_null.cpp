// Exact nullspace of each centered pair tangent block, prime 127.
#include <iostream>
#include <vector>
#include <array>
#include <cstdlib>
#include <omp.h>
using namespace std;
#ifndef FIELD_PRIME
#define FIELD_PRIME 127
#endif
constexpr int P=FIELD_PRIME, C=216;
int mod(int x){x%=P;return x<0?x+P:x;}
int inv(int x){for(int y=1;y<P;y++)if(x*y%P==1)return y;abort();}
int main(){int M,N;cin>>M>>N;vector<array<int,15>> F(M*N);for(auto& f:F)for(auto& x:f)cin>>x;vector<pair<int,int>> edges;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)edges.emplace_back(i,j);vector<vector<int>> output(edges.size());
#pragma omp parallel for schedule(dynamic)
for(int e=0;e<(int)edges.size();e++){auto [i,j]=edges[e];vector<int>A(M*C),piv;for(int m=0;m<M;m++){int c=0;for(int a=0;a<15;a++)for(int b=0;b<15;b++)if(a>=3||b>=3)A[m*C+c++]=F[m*N+i][a]*F[m*N+j][b]%P;}auto orig=A;int r=0;
for(int c=0;c<C&&r<M;c++){int k=r;while(k<M&&!A[k*C+c])k++;if(k==M)continue;for(int b=c;b<C;b++)swap(A[k*C+b],A[r*C+b]);int z=inv(A[r*C+c]);for(int b=c;b<C;b++)A[r*C+b]=A[r*C+b]*z%P;for(int a=r+1;a<M;a++){int f=A[a*C+c];if(f)for(int b=c+1;b<C;b++)A[a*C+b]=mod(A[a*C+b]-f*A[r*C+b]);A[a*C+c]=0;}piv.push_back(c);r++;}
if(r!=M)abort();vector<int> free;for(int c=0;c<C;c++){bool is=false;for(int p:piv)is|=p==c;if(!is)free.push_back(c);}auto& o=output[e];for(int f:free){vector<int>v(C);v[f]=1;for(int a=r-1;a>=0;a--){int t=0;for(int b=piv[a]+1;b<C;b++)t+=A[a*C+b]*v[b];v[piv[a]]=mod(-t);}for(int a=0;a<M;a++){int t=0;for(int b=0;b<C;b++)t+=orig[a*C+b]*v[b];if(t%P)abort();}o.insert(o.end(),v.begin(),v.end());}}
for(auto& o:output){for(int a:o)cout<<a<<' ';cout<<'\n';}}
