// Generated optical efficiencies of homogeneous spheres, Bohren-Huffman Mie sums.
// Compile g++ -O3 -std=c++17 mie.cpp -o mie ; input 5-column optical-index CSV.
// Independent inward logarithmic derivative recurrence and real-argument Riccati-Bessel recurrence.
#include <complex>
#include <vector>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <algorithm>
#include <stdexcept>
using C=std::complex<double>;
struct O{double e,a,g;};
O mie(double x,C m){
 int N=std::ceil(x+4*std::cbrt(x)+2),K=std::max(N+30,(int)std::ceil(std::abs(x*m)+30));
 std::vector<C>D(K+1,0.0),A(N+1),B(N+1);
 C z=x*m;
 for(int n=K;n>=1;n--){C t=double(n)/z;D[n-1]=t-1.0/(D[n]+t);}
 double p0=sin(x),p1=sin(x)/x-cos(x);
 C z0(p0,-cos(x)),z1(p1,-cos(x)/x-sin(x));
 double ext=0,sca=0,cross=0,adj=0;
 for(int n=1;n<=N;n++){
  C a=D[n]/m+double(n)/x,b=m*D[n]+double(n)/x;
  A[n]=(a*p1-p0)/(a*z1-z0);B[n]=(b*p1-p0)/(b*z1-z0);
  ext+=(2*n+1)*(A[n].real()+B[n].real());
  sca+=(2*n+1)*(std::norm(A[n])+std::norm(B[n]));
  cross+=double(2*n+1)/(n*(n+1.0))*(A[n]*std::conj(B[n])).real();
  if(n>1){double q=double(n-1)*(n+1)/n;adj+=q*(A[n-1]*std::conj(A[n])+B[n-1]*std::conj(B[n])).real();}
  double f=(2*n+1.0)/x,p2=f*p1-p0;C z2=f*z1-z0;p0=p1;p1=p2;z0=z1;z1=z2;
 }
 double qe=2*ext/x/x,qs=2*sca/x/x,qa=qe-qs,g=2*(cross+adj)/sca;
 if(qe<=0||qa< -1e-7||!std::isfinite(g)||std::abs(g)>1.00001)throw std::runtime_error("Mie physical bound");
 return {qe,std::max(0.0,qa),std::clamp(g,-1.0,1.0)};
}
int main(){
 std::string l;std::cout<<std::setprecision(12);
 while(getline(std::cin,l)){
  std::replace(l.begin(),l.end(),',',' ');std::istringstream s(l);double w,nc,kc,nw,kw;if(!(s>>w>>nc>>kc>>nw>>kw))return 2;
  for(int id=0;id<2;id++){
   std::vector<double> radii=id==0?std::vector<double>{46,100,1000}:std::vector<double>{4,10,100,200};
   for(double r:radii){double qE=0,qA=0,qG=0; // 3 radii bracket resonance, mass-normalized.
    for(double factor:{.9,1.,1.1}){
     auto z=mie(2*M_PI*r*factor/w,id==0?C(nc,kc):C(nw,kw));
     qE+=z.e/factor/3;qA+=z.a/factor/3;qG+=(z.e-z.a)*z.g/factor/3;
    }
    std::cout<<id<<","<<r<<","<<w<<","<<qE<<","<<qA<<","<<qG/(qE-qA)<<"\n";
   }
  }
 }
}
