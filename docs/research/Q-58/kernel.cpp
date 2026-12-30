#include <cmath>
#include <algorithm>
#include <cstddef>
#include <cstdint>
extern "C" void sweep(double* v,const double* z,const double* A,const int64_t* a,const int64_t* b,const double* d,const double* w,size_t n,double dt,double nu,double rough,double g,double* out){
  double diss=0, moved=0; size_t transfers=0;
  for(size_t i=0;i<n;++i){
    int64_t s=a[i],t=b[i]; double hs=v[s]/A[s],ht=v[t]/A[t];
    double D=(z[s]-z[t])+(hs-ht);
    if(D<0){std::swap(s,t);std::swap(hs,ht);D=-D;}
    double h=hs-std::max(0.,z[t]-z[s]);
    if(!(D>0 && h>0 && v[s]>0)) continue;
    auto q=[&](double hh,double dd){if(!(hh>0 && dd>0))return 0.;double aa=3*nu,bb=g*hh*hh*(dd/d[i]),cc=g*rough*rough*std::pow(hh,2./3.);return w[i]*hh*(2*bb/(aa+std::sqrt(aa*aa+4*cc*bb)));};
    double inv=1/A[s]+1/A[t],eq=D/inv,hi=std::min({v[s],eq,h*A[s],dt*q(h,D)}),lo=0;
    for(int k=0;k<37;++k){double x=(lo+hi)/2; if(x<dt*q(std::max(0.,h-x/A[s]),std::max(0.,D-x*inv)))lo=x;else hi=x;}
    double x=(lo+hi)/2,old=v[s],dest=v[t],quant=std::max(std::nextafter(old,INFINITY)-old,std::nextafter(dest+x,INFINITY)-(dest+x));
    x=std::floor(x/quant)*quant;double debit=old-(old-x);
    if(debit<0||debit>eq||debit>h*A[s]||debit>old)continue;
    v[s]=old-debit;v[t]=dest+debit;diss+=D*debit-0.5*debit*debit*inv;moved+=debit;transfers+=(debit>0);
  }
  out[0]+=diss;out[1]+=moved;out[2]+=transfers;
}
