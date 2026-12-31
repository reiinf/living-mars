"""Independent endpoint atmospheric enthalpy partition; no chemical claims."""
import model as x
import json,numpy as np
P=x.P;D=x.D
rows,_=x.frames();ix,initial,src=x.e.opening(4)
def split(Q):
 q,a=x.rad.coupled.q108.geometry(Q,ix['z'],x.p);d=q[:,:,0]-q[:,:,5];v=q[:,:,6]
 dry=x.p.cp*d*a['T'];H=a['H'];water=H-dry
 return dict(T=a['T'][0].tolist(),dryMass=d[0].tolist(),waterMass=q[0,:,5].tolist(),vaporMass=v[0].tolist(),dryH=dry[0].tolist(),waterH=water[0].tolist(),totalH=H[0].tolist(),P=a['Pb'][0])
out={lab:split(rr[-1]['state'][0])for lab,rr in rows.items()};out['initial']=split(initial[0]);base=out['none'];matched={}
for lab in ('shallow','middle','deep'):
 z=out[lab];d=np.array(z['dryH'])-base['dryH'];w=np.array(z['waterH'])-base['waterH'];H=np.array(z['totalH'])-base['totalH']
 assert np.max(abs(H-d-w))<1e-6
 matched[lab]=dict(drySensible=d.tolist(),waterEnthalpy=w.tolist(),total=H.tolist(),drySensibleTotal=float(sum(d)),waterEnthalpyTotal=float(sum(w)),atmosphericThermalTotal=float(sum(H)))
controls={}
for lab,z in out.items():
 C=np.array(z['dryMass'])*x.p.cp
 controls[lab]=dict(dryCapacity_JperK=float(sum(C)),dryOnlyHeatTo273p15=float(C@(273.15-np.array(z['T']))),scope='uniform whole dry column sensible heating only; not necessary for local melt')
json.dump(dict(endpoints=out,matched=matched,wholeDryColumnControls=controls),open(P/'airparts.json','w'),indent=2);print(matched)
