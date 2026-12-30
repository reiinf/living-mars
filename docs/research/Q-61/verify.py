"""Independent Q59/Q37-Q39 terrain binding, actual production entry point run()."""
import importlib.util,sys,json,hashlib,time
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent; D=P.parent

def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q37=load('q61_q37',D/'Q-37/core/thermo.py');q39=load('q61_q39',D/'Q-39/core/balanced.py')
j59=json.loads((D/'Q-59/results.json').read_text());T=j59['sourceGrid'][1]['TK'];p0=j59['sourceGrid'][1]['referenceSeaLevelPa'];H=j59['sourceGrid'][1]['Hm'];g=j59['gravity'];R=j59['radiusM'];M=j59['finiteDryMassKg'];p=q37.Parameters(R=j59['dryR'],g=g)
assert abs(H-p.R*T/g)<1e-8

def rel(a,b):return float(np.max(abs(a-b))/max(1.,np.max(abs(a)),np.max(abs(b))))
def wnorm(x,m):return float(np.sqrt(np.sum(m.area*np.sum(x*x,axis=-1))/m.area.sum()))
def source(q,z,m,p):
 # Independent exact axial integral of a constant face pressure over a great circle.
 s=q[:,0];u=q[:,1:4]/s[:,None];t=(q[:,4]/s-.5*np.sum(u*u,axis=1)-p.g*z)/p.cp
 h=np.maximum(z[m.l],z[m.r]);P=p.R*s*t
 a=P[m.l]*np.exp(-p.g*(h-z[m.l])/(p.R*t[m.l]));b=P[m.r]*np.exp(-p.g*(h-z[m.r])/(p.R*t[m.r]))
 # Integral K.n dl = R²(sin(lat endpoint 2)-sin(lat endpoint 1)); explicit endpoints.
 edge=m.length/(2*m.radius);tau=np.cross(m.mid,m.normal)
 end1=np.cos(edge)[:,None]*m.mid-np.sin(edge)[:,None]*tau
 end2=np.cos(edge)[:,None]*m.mid+np.sin(edge)[:,None]*tau
 integ=m.radius**2*(end2[:,2]-end1[:,2]);return float(np.sum((a-b)*integ,dtype=np.longdouble))

def actual(q,z,m,seconds,work=True):
 # Inspect two latest actual calls per accepted SSPRK2 stage; no changes to RHS.
 prev=q37.Reconstruction; track=[]; totals={'stages':0,'flux_mass_res':0.,'flux_energy_res':0.,'axial_rate_res':0.,'torque_agreement_res':0.,'gross_donor':0.,'torque_Nms':0.}
 class Audit(prev):
  def calc(self,q,z,p,limited=True,work=True):
   rhs,F,E=super().calc(q,z,p,limited,work);v=source(q,z,m,p)
   drj=q37.axial_density(rhs,m,p);lhs=float(np.sum(m.area*drj,dtype=np.longdouble));scale=max(1.,float(np.sum(abs(m.area*drj),dtype=np.longdouble)))
   track.append((v,abs(v-lhs)/scale,abs(v-self.terrain_torque_rate)/scale))
   if len(track)>2:track.pop(0)
   return rhs,F,E
 def callback(**k):
  dt=k['dt'];A=m.area
  # Separate edge list summation, not m.accumulate.
  def divergence(F):return (np.bincount(m.r,weights=F,minlength=m.n)-np.bincount(m.l,weights=F,minlength=m.n))/A
  for field,name in [('sigma','mass'),('energy','energy')]:
   f1=k[name+'_flux1'];f2=k[name+'_flux2'];x=k['old_'+field];y=k['stage1_'+field];out=k['final_'+field]
   r=max(rel(y,x+dt*divergence(f1)),rel(out,x+dt*.5*divergence(f1+f2)))
   totals['flux_'+name+'_res']=max(totals['flux_'+name+'_res'],r)
  for x,f in [(k['old_sigma'],k['mass_flux1']),(k['stage1_sigma'],k['mass_flux2'])]:
   gross=(np.bincount(m.l,weights=np.maximum(f,0),minlength=m.n)+np.bincount(m.r,weights=np.maximum(-f,0),minlength=m.n));totals['gross_donor']=max(totals['gross_donor'],float(np.max(dt*gross/(A*x))))
  assert len(track)==2
  totals['stages']+=2;totals['torque_Nms']+=dt*.5*(track[0][0]+track[1][0]);totals['axial_rate_res']=max(totals['axial_rate_res'],track[0][1],track[1][1]);totals['torque_agreement_res']=max(totals['torque_agreement_res'],track[0][2],track[1][2]);track.clear()
 q37.Reconstruction=Audit
 try:out,info=q37.run(q,z,m,p,seconds,axial=True,work=work,on_flux=callback)
 finally:q37.Reconstruction=prev
 j0=q37.axial_density(q,m,p);j1=q37.axial_density(out,m,p);dJ=float(np.sum(m.area*(j1-j0),dtype=np.longdouble));Jscale=float(np.sum(m.area*abs(j0),dtype=np.longdouble));totals['independent_axial_budget']=abs(dJ-totals['torque_Nms'])/Jscale
 return out,dict(info,**totals)

def metrics(q,out,z,m):
 s,u,t,_=q37.vars(out,p,z);s0,_,t0,_=q37.vars(q,p,z)
 return dict(rmsWindMps=wnorm(u,m),maxWindMps=float(np.linalg.norm(u,axis=1).max()),densityRelativeL1=float(m.area@abs(s-s0)/(m.area@s0)),maxTemperatureChangeK=float(np.max(abs(t-t0))))

def main():
 results=[];pert=[]
 for lv in [2,3]:
  m=q37.Mesh(lv,R);d=np.load(D/f'Q-59/terrain-{m.n}.npz');assert np.array_equal(d['xyz'],m.xyz) and np.array_equal(d['meshArea'],m.area)
  s=d['dryMassKgM2'][1];zm=d['elevationMean'];z=-H*np.log(g*s/p0);sm=d['dryMassMeanElevationApproxKgM2'][1]
  print('cells',m.n,'z delta',float(np.max(abs(z-zm))),flush=True)
  for label,den,height,solver,seconds in [('effective',s,z,'terrain',88775.),('literal_mean_matched',sm,zm,'terrain',3600.),('literal_mean_mismatch',s,zm,'terrain',3600.),('flat',s,np.zeros(m.n),'flat',3600.)]:
   q=q37.state(den,T,m,p,z=height);start=time.process_time()
   if solver=='terrain':out,info=actual(q,height,m,seconds)
   else:out,info=q39.run(q,height,m,p,seconds)
   r=dict(cells=m.n,case=label,seconds=seconds,globalStockError=float(m.area@den/M-1),heightMin=float(height.min()),heightMax=float(height.max()),maxEffectiveMinusMean=float(np.max(abs(z-zm))),cpu=time.process_time()-start,**metrics(q,out,height,m),**info);results.append(r);print(label,r['rmsWindMps'],r['mass_relative'],flush=True)
  # Actual instantaneous acceleration of smooth perturbation relative to exact well-balanced local background.
  f=m.xyz[:,0]+.4*m.xyz[:,1]*m.xyz[:,2];grad=np.column_stack((np.ones(m.n),.4*m.xyz[:,2],.4*m.xyz[:,1]));grad-=np.sum(grad*m.xyz,axis=1)[:,None]*m.xyz
  for eps in [.01,.001]:
   den=s*(1+eps*f);den*=M/(m.area@den);q=q37.state(den,T,m,p,z=z);rec=q37.Reconstruction(m,True);rhs,F,E=rec.calc(q,z,p);v=rhs[:,1:4]/den[:,None];exact=-p.R*T*eps*grad/(R*(1+eps*f[:,None]));error=wnorm(v-exact,m)/wnorm(exact,m)
   pert.append(dict(cells=m.n,eps=eps,instantAccelerationRelativeL2=error,actualAccelerationRms=wnorm(v,m),exactAccelerationRms=wnorm(exact,m),cosine=float(np.sum(m.area[:,None]*v*exact)/(wnorm(v,m)*wnorm(exact,m)*m.area.sum()))))
  den=s*(1+.01*f);den*=M/(m.area@den);q=q37.state(den,T,m,p,z=z);out,info=actual(q,z,m,3600.);rr=dict(cells=m.n,case='perturbed',seconds=3600.,globalStockError=float(m.area@den/M-1),**metrics(q,out,z,m),**info);results.append(rr)
  q2=q37.state(q[:,0],T,m,p,z=z+1e5);out2,info2=actual(q2,z+1e5,m,3600.);a,b,c,_=q37.vars(out,p,z);aa,bb,cc,_=q37.vars(out2,p,z+1e5);rr['gaugeHeightShiftM']=1e5;rr['gaugeWindMaxMps']=float(np.max(np.linalg.norm(b-bb,axis=1)));rr['gaugeMassRelative']=rel(a,aa);rr['gaugeTemperatureMaxK']=float(np.max(abs(c-cc)));rr['gaugeEnergyRelative']=rel(out[:,4],out2[:,4]-aa*p.g*1e5)
  print('pert',pert[-2:],rr['rmsWindMps'],rr['independent_axial_budget'],flush=True)
 hashes={str(x.relative_to(D)):hashlib.sha256(x.read_bytes()).hexdigest() for x in [D/'Q-37/core/thermo.py',D/'Q-39/core/balanced.py',D/'Q-59/results.json',D/'Q-59/terrain-320.npz',D/'Q-59/terrain-1280.npz']}
 (P/'results.json').write_text(json.dumps(dict(scope='Q59 one-layer terrain binding, exact existing Q37 axial pressure-work, Q39 flat control',T=T,gasR=p.R,cp=p.cp,H=H,M=M,sourceSha=hashes,results=results,perturbation=pert),indent=2,allow_nan=False))
def verify_existing():
 data=json.loads((P/'results.json').read_text());rr=data['results'];assert len(rr)==10
 for x in rr:
  assert abs(x['mass_relative'])<2e-14 and abs(x['energy_relative_residual'])<2e-14
  if x['case']=='effective': assert x['rmsWindMps']<1e-10 and x['maxTemperatureChangeK']<1e-10 and x['densityRelativeL1']<1e-13
  if x['case']=='literal_mean_matched': assert x['rmsWindMps']<1e-10
  if x['case']=='literal_mean_mismatch': assert x['rmsWindMps']>.1
  if x['case']=='flat': assert x['rmsWindMps']>10
  if x['case']!='flat':
   assert x['stages']==2*x['steps'] and x['gross_donor']<1
   for k in ['flux_mass_res','flux_energy_res','axial_rate_res','torque_agreement_res','independent_axial_budget']:assert x[k]<2e-14
  if x['case']=='perturbed':
   assert abs(x['globalStockError'])<2e-14
   assert .1<x['rmsWindMps']<1 and x['gaugeWindMaxMps']<1e-9 and x['gaugeMassRelative']<1e-12 and x['gaugeTemperatureMaxK']<1e-8 and x['gaugeEnergyRelative']<1e-12
 for eps in [.01,.001]:
  a,b=[x for x in data['perturbation'] if x['eps']==eps];assert b['instantAccelerationRelativeL2']<a['instantAccelerationRelativeL2']<.1
 for path,h in data['sourceSha'].items(): assert hashlib.sha256((D/path).read_bytes()).hexdigest()==h
 print('10 actual cases, 4 perturbation acceleration controls, input hashes verified')
if __name__=='__main__':
 if '--verify-existing' not in sys.argv:main()
 verify_existing()
