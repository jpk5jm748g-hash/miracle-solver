// Elastic waves in the two-sided TPV35 model, 4th order in space, 2nd in time; force at a surface station, tractions on the fault (reciprocity).
// usage: fd dx x0 x1 y0 y1 z1 sponge T comp sx sy out     (km, s)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <cstring>
#include <omp.h>
using namespace std;typedef float F;
struct L{double d,vp,vs,r;};vector<L> rd(const char*f){vector<L>v;FILE*p=fopen(f,"r");double a,b,c,d;while(fscanf(p,"%lf %lf %lf %lf",&a,&b,&c,&d)==4)v.push_back({a,b,c,d});fclose(p);return v;}
int main(int c,char**a){double dx=atof(a[1]),X0=atof(a[2]),X1=atof(a[3]),Y0=atof(a[4]),Y1=atof(a[5]),Z1=atof(a[6]);int sp=atoi(a[7]);double T=atof(a[8]);int comp=atoi(a[9]);double sx=atof(a[10]),sy=atof(a[11]);
 int nx=lround((X1-X0)/dx)+2*sp+4,ny=lround((Y1-Y0)/dx)+2*sp+4,nz=lround(Z1/dx)+sp+4;X0-=(sp+2)*dx;
 int jf=lround(-Y0/dx)+sp+2; // fault between node jf and jf+1: y(j)=(j-jf-.5)*dx
 double dt=.0100*dx/.15;int nt=lround(T/dt);vector<L> M[2]={rd("near.txt"),rd("far.txt")};
 auto at=[&](int s,double z){for(auto&l:M[s])if(z<l.d)return l;return M[s].back();};
 // tables: 0 near,1 far,2 on the fault plane. cell average over depth
 vector<F> la[2],mu[3],muh[3],rb[3],rbh[2],l2[2],rt[2];auto avg=[&](int s,double z,double&r,double&im,double&il){r=im=il=0;double lm=0;int n=20;for(int q=0;q<n;q++){L l=at(s,max(0.,z)+0*q+((q+.5)/n-.5)*dx<0?0.:z+((q+.5)/n-.5)*dx);double m=l.r*l.vs*l.vs/1e3,k=l.r*l.vp*l.vp/1e3;r+=l.r/1000/n;im+=1/m/n;il+=1/(k-2*m)/n;}};
 for(int s=0;s<3;s++){mu[s].resize(nz);muh[s].resize(nz);rb[s].resize(nz);if(s<2){rbh[s].resize(nz);la[s].resize(nz);l2[s].resize(nz);rt[s].resize(nz);}}
 double h=dt/dx;for(int k=0;k<nz;k++){double r[2],m[2],l[2],rh[2],mh[2],lh[2];for(int s=0;s<2;s++){avg(s,k*dx,r[s],m[s],l[s]);avg(s,(k+.5)*dx,rh[s],mh[s],lh[s]);
   mu[s][k]=h/m[s];muh[s][k]=h/mh[s];rb[s][k]=h/r[s];rbh[s][k]=h/rh[s];la[s][k]=h/l[s];l2[s][k]=h*(1/l[s]+2/m[s]);rt[s][k]=(1/l[s])/(1/l[s]+2/m[s]);}
   mu[2][k]=h*2/(m[0]+m[1]);muh[2][k]=h*2/(mh[0]+mh[1]);rb[2][k]=h*2/(r[0]+r[1]);}
 // units: km, km/s, density g/cm3 -> stress in GPa; force in GPa km^2 = 1e15 N
 size_t N=(size_t)nx*ny*nz;auto al=[&](){F*p=(F*)aligned_alloc(64,(N*4+63)/64*64);
#pragma omp parallel for
  for(int i=0;i<nx;i++)memset(p+(size_t)i*ny*nz,0,sizeof(F)*ny*nz);return p;};
 F*vx=al(),*vy=al(),*vz=al(),*xx=al(),*yy=al(),*zz=al(),*xy=al(),*xz=al(),*yz=al();size_t di=(size_t)ny*nz,dj=nz;const F A=9./8,B=-1./24;
 vector<F> gx(nx,1),gy(ny,1),gz(nz,1);auto g=[&](int d){return d<sp?(F)exp(-pow(2.4/sp*(sp-d)*.1,2)*1.0):(F)1;};for(int i=0;i<nx;i++)gx[i]=g(min(i,nx-1-i));for(int j=0;j<ny;j++)gy[j]=g(min(j,ny-1-j));for(int k=0;k<nz;k++)gz[k]=g(nz-1-k);
 // source weights
 struct W{size_t p;double w;};vector<W> S;double xi=(sx-X0)/dx-(comp==0?.5:0),yi=(comp==1)?sy/dx+jf:sy/dx+jf+.5;int i0=floor(xi),j0=floor(yi);double fx=xi-i0,fy=yi-j0;if(comp!=1&&j0==jf){fy=sy>0?1:0;}
 int sd=sy>0;auto rho=[&](int j){return comp==2?rbh[sd][0]:(comp==1&&j==jf)?rb[2][0]:rb[sd][0];};
 for(int p=0;p<2;p++)for(int q=0;q<2;q++){double w=(p?fx:1-fx)*(q?fy:1-fy);if(w>0)S.push_back({(size_t)(i0+p)*di+(j0+q)*dj,w*rho(j0+q)/(dx*dx)*(comp==2?1.:2.)});} // half cell at the surface for vx,vy
 F*V=comp==0?vx:comp==1?vy:vz;double Tp=.5;int CX=40,CZ=16;vector<float> out;out.reserve((nt/4+1)*2*CX*CZ);vector<double> cn(2*CX*CZ,0);
 auto cell=[&](double x,double z){int p=floor((x+30)/1.),q=floor(z/(15.5/16));return (p<0||p>=CX||q<0||q>=CZ)?-1:q*CX+p;};
 for(int i=0;i<nx;i++)for(int k=0;k<nz;k++){int q=cell(X0+(i+.5)*dx,k*dx);if(q>=0)cn[q]+=k?1:.5;q=cell(X0+i*dx,(k+.5)*dx);if(q>=0)cn[CX*CZ+q]++;}
 for(int n=0;n<nt;n++){
#pragma omp parallel for schedule(static)
  for(int i=2;i<nx-2;i++)for(int j=2;j<ny-2;j++){size_t o=i*di+j*dj;int s=j>jf;const F*R=rb[s].data(),*RH=rbh[s].data(),*RF=j==jf?rb[2].data():R;F gg=gx[i]*gy[j];
   F*__restrict ax=vx+o,*__restrict ay=vy+o,*__restrict az=vz+o;const F*Sx=xx+o,*Sy=yy+o,*Sz=zz+o,*Pxy=xy+o,*Pxz=xz+o,*Pyz=yz+o;
   auto DZm=[&](const F*p,int k)->F{F m1=k>=1?p[k-1]:-p[0],m2=k>=2?p[k-2]:(k==1?-p[0]:-p[1]);return A*(p[k]-m1)+B*(p[k+1]-m2);};
   auto up=[&](int k,F dxz,F dyz,F dzz){ax[k]=gg*gz[k]*(ax[k]+R[k]*(A*(Sx[k+di]-Sx[k])+B*(Sx[k+2*di]-Sx[(long)k-(long)di])+A*(Pxy[k]-Pxy[(long)k-(long)dj])+B*(Pxy[k+dj]-Pxy[(long)k-2*(long)dj])+dxz));
     ay[k]=gg*gz[k]*(ay[k]+RF[k]*(A*(Pxy[k]-Pxy[(long)k-(long)di])+B*(Pxy[k+di]-Pxy[(long)k-2*(long)di])+A*(Sy[k+dj]-Sy[k])+B*(Sy[k+2*dj]-Sy[(long)k-(long)dj])+dyz));
     az[k]=gg*gz[k]*(az[k]+RH[k]*(A*(Pxz[k]-Pxz[(long)k-(long)di])+B*(Pxz[k+di]-Pxz[(long)k-2*(long)di])+A*(Pyz[k]-Pyz[(long)k-(long)dj])+B*(Pyz[k+dj]-Pyz[(long)k-2*(long)dj])+dzz));};
   for(int k=0;k<2;k++)up(k,DZm(Pxz,k),DZm(Pyz,k),A*(Sz[k+1]-Sz[k])+B*(Sz[k+2]-(k?Sz[k-1]:-Sz[1])));
#pragma omp simd
   for(int k=2;k<nz-2;k++)up(k,A*(Pxz[k]-Pxz[k-1])+B*(Pxz[k+1]-Pxz[k-2]),A*(Pyz[k]-Pyz[k-1])+B*(Pyz[k+1]-Pyz[k-2]),A*(Sz[k+1]-Sz[k])+B*(Sz[k+2]-Sz[k-1]));}
  double t=(n+.5)*dt;if(t<Tp){double p=2/Tp*pow(sin(M_PI*t/Tp),2);for(auto&w:S)V[w.p]+=w.w*p;} // rb=dt/(dx rho): dv=dt F/(rho dx^3)
#pragma omp parallel for schedule(static)
  for(int i=2;i<nx-2;i++)for(int j=2;j<ny-2;j++){size_t o=i*di+j*dj;int s=j>jf,e=j==jf?2:s;const F*LA=la[s].data(),*L2=l2[s].data(),*MU=mu[s].data(),*ME=mu[e].data(),*MH=muh[s].data(),*MHE=muh[e].data();F gg=gx[i]*gy[j];const F*ax=vx+o,*ay=vy+o,*az=vz+o;
   F*__restrict Sx=xx+o,*__restrict Sy=yy+o,*__restrict Sz=zz+o,*__restrict Pxy=xy+o,*__restrict Pxz=xz+o,*__restrict Pyz=yz+o;
   auto up=[&](int k,F ez,F uz,F wz){F ex=A*(ax[k]-ax[(long)k-(long)di])+B*(ax[k+di]-ax[(long)k-2*(long)di]),ey=A*(ay[k]-ay[(long)k-(long)dj])+B*(ay[k+dj]-ay[(long)k-2*(long)dj]);F G=gg*gz[k];
     Sx[k]=G*(Sx[k]+L2[k]*ex+LA[k]*(ey+ez));Sy[k]=G*(Sy[k]+L2[k]*ey+LA[k]*(ex+ez));Sz[k]=G*(Sz[k]+L2[k]*ez+LA[k]*(ex+ey));
     Pxy[k]=G*(Pxy[k]+ME[k]*(A*(ax[k+dj]-ax[k])+B*(ax[k+2*dj]-ax[(long)k-(long)dj])+A*(ay[k+di]-ay[k])+B*(ay[k+2*di]-ay[(long)k-(long)di])));
     Pxz[k]=G*(Pxz[k]+MH[k]*(uz+A*(az[k+di]-az[k])+B*(az[k+2*di]-az[(long)k-(long)di])));
     Pyz[k]=G*(Pyz[k]+MHE[k]*(wz+A*(az[k+dj]-az[k])+B*(az[k+2*dj]-az[(long)k-(long)dj])));};
   {F ex=A*(ax[0]-ax[-(long)di])+B*(ax[di]-ax[-2*(long)di]),ey=A*(ay[0]-ay[-(long)dj])+B*(ay[dj]-ay[-2*(long)dj]);up(0,-rt[s][0]*(ex+ey),ax[1]-ax[0],ay[1]-ay[0]);Sz[0]=0;}
   up(1,az[1]-az[0],A*(ax[2]-ax[1])+B*(ax[3]-ax[0]),A*(ay[2]-ay[1])+B*(ay[3]-ay[0]));
#pragma omp simd
   for(int k=2;k<nz-2;k++)up(k,A*(az[k]-az[k-1])+B*(az[k+1]-az[k-2]),A*(ax[k+1]-ax[k])+B*(ax[k+2]-ax[k-1]),A*(ay[k+1]-ay[k])+B*(ay[k+2]-ay[k-1]));}
  if(n%4==3){vector<double> r(2*CX*CZ,0);for(int i=0;i<nx;i++)for(int k=0;k<nz;k++){size_t o=i*di+jf*dj+k;int q=cell(X0+(i+.5)*dx,k*dx);if(q>=0)r[q]+=(k?1:.5)*xy[o];q=cell(X0+i*dx,(k+.5)*dx);if(q>=0)r[CX*CZ+q]+=yz[o];}
   for(int q=0;q<2*CX*CZ;q++)out.push_back(r[q]/max(cn[q],1.));}
 }
 FILE*f=fopen(a[12],"wb");fwrite(out.data(),4,out.size(),f);fclose(f);double m=0;for(float q:out)m=max(m,(double)fabs(q));printf("grid %d %d %d steps %d dt %.4f max %.4g\n",nx,ny,nz,nt,dt,m);}
