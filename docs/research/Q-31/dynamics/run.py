import json
import numpy as np
from model import *
def example(n,pressure,kind,f,drag,t):
    L=1e6
    p=Parameters(L/n,L/n,f=f,drag=drag)
    x=(np.arange(n)+.5)*p.dx
    X,Y=np.meshgrid(x,x)
    z=1800*np.sin(2*np.pi*X/L)*np.cos(2*np.pi*Y/L) if 'terrain' in kind else np.zeros_like(X)
    s=equilibrium(z,p,pressure/p.g)
    if kind=='uniform-over-terrain': s=np.full_like(z,pressure/p.g)
    if kind in ('pressure','pressure-reverse','pressure-terrain'):
        s*=1+(-1 if kind=='pressure-reverse' else 1)*.025*np.sin(2*np.pi*X/L)
        s*=pressure/p.g/s.mean()
    q=state(s); out,log=run(q,z,p,t)
    u=out[1]/out[0];v=out[2]/out[0]
    return dict(n=n,pressure_pa=pressure,kind=kind,f_s=f,drag_s=drag,time_s=t,peak_wind=float(np.max(np.hypot(u,v))),rms_wind=float(np.sqrt(np.mean(u*u+v*v))),
         rms_east=float(np.sqrt(np.mean(u*u))),rms_north=float(np.sqrt(np.mean(v*v))),
         mass_relative_error=float(out[0].sum()/s.sum()-1),
         final_pressure_range_pa=[float(p.g*out[0].min()),float(p.g*out[0].max())],
         initial_pressure_range_pa=[float(p.g*s.min()),float(p.g*s.max())],
         signed_fourier_east=float(np.mean(u*np.cos(2*np.pi*X/L))),
         energy_changes=log)
def main():
    cases=[]
    # relative pressure anomaly same in two different background atmospheres; tests no fake pressure dependence
    for p0 in (636,13000):
      for f,drag,k in ((0,0,'pressure'),(9e-5,0,'pressure'),(9e-5,2e-5,'pressure'),(9e-5,2e-5,'pressure-reverse'),
                       (9e-5,2e-5,'uniform-over-terrain'),(9e-5,2e-5,'rest-terrain'),(9e-5,2e-5,'pressure-terrain')):
        cases.append(example(48,p0,k,f,drag,1800))
    resolution=[example(n,636,'pressure',9e-5,2e-5,1800) for n in (24,48,96)]
    return dict(cases=cases,resolution=resolution)
if __name__=='__main__':print(json.dumps(main(),indent=2))
