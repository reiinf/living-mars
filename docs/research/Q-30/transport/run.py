import json
from transport import *
def patch(g):
    # Explicit synthetic plume: total 10 um peak equivalent water in one
    # patch (0.01 kg/m2), dry background 0.001 kg/m2, not added to IX.
    lon=g.lonc[None,:]; lat=g.latc[:,None]
    d=(lon-np.deg2rad(40)+np.pi)%(2*np.pi)-np.pi
    w=(.001+.009*np.exp(-(d/.27)**2-(lat/.30)**2))/(g.p/G)
    T=np.broadcast_to(210+9*np.cos(lon)*np.cos(lat)-9*np.sin(lat)**2,w.shape)
    # initial all-water vapor enthalpy; immediate equilibrium might repartition.
    h=CP*T+LS*w
    return w,h
out={}
for p in (636.,13000.):
 for ny,nx in [(18,36),(36,72),(72,144)]:
  for u,eddy,label in [(0,0,'still'),(10,0,'east'),(-10,0,'west'),(10,4,'eddy')]:
   g=Grid(ny,nx,p,u,eddy);w,h=patch(g)
   x=np.stack((w,h,np.ones_like(w)))
   y,n=g.run(x,88775.)
   T,v,ice=equilibrium(y[0],y[1],p)
   Ti,vi,ii=equilibrium(w,h,p)
   err=np.sum((y-x)*g.mass,axis=(-2,-1))/np.sum(x*g.mass,axis=(-2,-1))
   out[f'{p:g}/{ny}x{nx}/{label}']=dict(steps=n,max_fractional_closure=float(max(abs(err))),dry_uniform_error=float(np.max(abs(y[2]-1))),
       min_water_ratio=float(y[0].min()),initial_centroid_deg=centroid(g,w),centroid_deg=centroid(g,y[0]),
       plume_peak_retained=float((y[0].max()-w.min())/(w.max()-w.min())),energy_closure=float(np.max(abs(CP*T+LS*v-y[1]))),
       initial_cloud_kg=float(np.sum(ii*g.mass)),cloud_kg=float(np.sum(ice*g.mass)),
       vapor_kg=float(np.sum(v*g.mass)),water_kg=float(np.sum(w*g.mass)),temperature_k=[float(T.min()),float(T.max())])
# Separate finite external heat-flux stress test; unchanged initial mass/enthalpy.
for p in (636.,13000.):
 for u,label in [(0,'still'),(10,'east'),(-10,'west')]:
    g=Grid(36,72,p,u);w,h=patch(g)
    a,b,exported,n=cooling_run(g,w,h,88775.)
    T,v,ic=equilibrium(a,b,g.p)
    hin=float(np.sum(h*g.mass))
    out[f'cooling/{p:g}/{label}']=dict(steps=n,water_kg=float(np.sum(w*g.mass)),water_relative_error=float(np.sum((a-w)*g.mass)/np.sum(w*g.mass)),cloud_kg=float(np.sum(ic*g.mass)),exported_j=exported,enthalpy_relative_error=float((np.sum((b-h)*g.mass)+exported)/hin),min_temperature_k=float(T.min()),centroid_deg=centroid(g,a))
print(json.dumps(out,indent=2,sort_keys=True))
