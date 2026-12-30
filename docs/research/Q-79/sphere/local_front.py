"""One localized actual MOLA cloud plus remote strictly-undersaturated sharp water front.
Variance on fixed gas band is a diagnostic, not exact regional weather reference.
"""
from test import *
for lev in (2,3):
 m,z,dry,_,_,_=setup(lev);x,y,zz=m.xyz.T;W=.001*dry*(x>0);j=int(np.argmax(x));W[j]=250.;s=dry+W;T=np.full(m.n,T0);T[j]=thermo.TM-2;v=W.copy();v[j]=thermo.th.sat_v(T[j:j+1],s[j:j+1],W[j:j+1],p,'ice')[0];u=12*np.cross([0,0,1.],m.xyz);q=state(s,T,W,v,0.,m,p,z,u)
 band=abs(x)<.35
 def var(q):
  f=q[band,5]/q[band,0];A=m.area[band]*q[band,0];return float(A@((f-A@f/A.sum())**2)/A.sum())
 a,ai=q72.run(q,z,m,p,1800.,high=True);r,ri=runner('remote_gas_front_single_cloud',q,m,p,z,1800.,high=True);ri.update(cloud_cell=j,band_cells=int(band.sum()),initial_exact_empty=int(np.count_nonzero(W==0)),Q72_band_variance_ratio=var(a)/var(q),Q79_band_variance_ratio=var(r)/var(q),Q72_ledger=ai,Q72_final=diag(a,m,p,z),band_max_W_difference=float(np.max(abs(a[band,5]-r[band,5]))),band_mean_W_L1_difference=float(m.area[band]@abs(a[band,5]-r[band,5])/m.area[band].sum()));emit(ri)
