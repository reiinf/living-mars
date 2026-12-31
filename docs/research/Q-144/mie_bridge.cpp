#define main q14_original_main
#include "../Q-14/ice/mie.cpp"
#undef main
// Q14 exact recurrence, explicit radius and spectral input, plus tiny-x analytic Rayleigh only.
extern "C" int q144_mie(int n, const double* x, const double* nr, const double* ni, double* out){
 try{
 for(int j=0;j<n;j++){
  double z=x[j]; C m(nr[j],ni[j]);double E,A,G;
  if(z<1e-3){C f=(m*m-1.0)/(m*m+2.0);A=4*z*f.imag();double S=8.0/3*std::pow(z,4)*std::norm(f);E=A+S;G=0;}
  else{auto q=mie(z,m);E=q.e;A=q.a;G=q.g;}
  out[3*j]=E;out[3*j+1]=A;out[3*j+2]=G;
 }
 return 0;
 }catch(...){return 1;}
}
