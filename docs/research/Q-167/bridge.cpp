#define main q14_original_main
#include "../Q-14/ice/mie.cpp"
#undef main
#include <omp.h>
// Separate extended truncation test: same exact partial wave equations, larger N and starting depth.
// No forced positive result; negative absorption beyond tolerance rejects.
O extended(double x,C m,int fine){
 int N=std::ceil(x+(fine==2?8.:6.)*std::cbrt(x)+(fine==2?16:10)),K=std::max(N+(fine==2?320:160),(int)std::ceil(std::abs(x*m)+(fine==2?320:160)));
 std::vector<C>D(K+1,0.0); C z=x*m;
 for(int n=K;n>=1;n--){C t=double(n)/z;D[n-1]=t-1.0/(D[n]+t);}
 double p0=sin(x),p1=sin(x)/x-cos(x);C z0(p0,-cos(x)),z1(p1,-cos(x)/x-sin(x));
 double ext=0,sca=0,cross=0,adj=0;C prevA=0.,prevB=0.;
 for(int n=1;n<=N;n++){
  C a=D[n]/m+double(n)/x,b=m*D[n]+double(n)/x;
  C A=(a*p1-p0)/(a*z1-z0),B=(b*p1-p0)/(b*z1-z0);
  ext+=(2*n+1)*(A.real()+B.real());sca+=(2*n+1)*(std::norm(A)+std::norm(B));cross+=double(2*n+1)/(n*(n+1.0))*(A*std::conj(B)).real();
  if(n>1)adj+=double(n-1)*(n+1)/n*(prevA*std::conj(A)+prevB*std::conj(B)).real();
  prevA=A;prevB=B;
  double f=(2*n+1.0)/x,p2=f*p1-p0;C z2=f*z1-z0;p0=p1;p1=p2;z0=z1;z1=z2;
 }
 double qe=2*ext/x/x,qs=2*sca/x/x,qa=qe-qs,g=2*(cross+adj)/sca;
 if(qe<=0||qa< -1e-7||!std::isfinite(g)||std::abs(g)>1.00001)throw std::runtime_error("Mie physical bound");
 return {qe,std::max(0.0,qa),std::clamp(g,-1.0,1.0)};
}
extern "C" int q167_mie(int n,const double*x,const double*nr,const double*ni,double*out,int fine){
 int err=0;
 #pragma omp parallel for schedule(dynamic,32) num_threads(4) reduction(|:err)
 for(int j=0;j<n;j++){
 try{
   double z=x[j];C m(nr[j],ni[j]);double E,A,G;
   if(z<1e-3){C f=(m*m-1.0)/(m*m+2.0);A=4*z*f.imag();double S=8.0/3*std::pow(z,4)*std::norm(f);E=A+S;G=0;}
   else{auto q=fine?extended(z,m,fine):mie(z,m);E=q.e;A=q.a;G=q.g;}
   out[3*j]=E;out[3*j+1]=A;out[3*j+2]=G;
 }catch(...){err=1;}
 }
 return err;
}
