import json,hashlib,math,random
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import model as m
q=m.q;P=m.P;checks=0;worst={};rng=random.Random(94)
def ck(x,k):
 global checks
 assert x,k;checks+=1
def eq(k,a,b,tol):
 d=abs(a-b);worst[k]=max(worst.get(k,0.),d);ck(d<=tol,(k,a,b,tol))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
# Independent physical rectangles oracle: coverage, shared width, center distance.
for factor in (1,2,3,4):
 nx=4*factor;ny=2*factor;dx=rng.uniform(.1,.5);dy=rng.uniform(.1,.5);z=np.zeros((ny,nx));a=m.Mesh(z,dx,dy,factor,2*factor);rect=a.rect;edges={}
 for j,(x0,x1,y0,y1) in enumerate(rect):
  eq('area',a.area[j],(x1-x0)*(y1-y0)*dx*dy,1e-14)
  for k,(u0,u1,v0,v1) in enumerate(rect):
   if x1==u0 and min(y1,v1)>max(y0,v0):edges[(j,k,1)]=((x1-x0+u1-u0)*dx/2,(min(y1,v1)-max(y0,v0))*dy)
   if y1==v0 and min(x1,u1)>max(x0,u0):edges[(j,k,0)]=((y1-y0+v1-v0)*dy/2,(min(x1,u1)-max(x0,u0))*dx)
 ck(set(edges)=={(i,j,axis)for i,j,axis,d,w in a.edges},'exact face coverage')
 for i,j,axis,d,w in a.edges:
  x,y=edges[i,j,axis];eq('shared width',w,y,1e-14);eq('center distance',d,x,1e-14)
 eq('interface width',a.interface_width,ny*dy,1e-14)
 for col in a.colors:ck(len(set(np.r_[col[0],col[1]]))==2*len(col[0]),'disjoint native color')
 # independently solve random unequal-area interface face with actual native sweep.
 for i,j,axis,d,w in a.edges:
  if a.left[i]==a.left[j]:continue
  As,Ar=a.area[i],a.area[j];p=q.q48.Friction();vol=rng.uniform(.001,.01);vr=rng.uniform(0.,vol*min(.1,Ar/As*.5));head=vol/As-vr/Ar;h=vol/As;inv=1/As+1/Ar;dt=.37
  def flow(x):
   hh=max(0.,h-x/As);D=max(0.,head-x*inv);aa=3*p.nu;bb=m.G*hh*hh*D/d;cc=m.G*p.n*p.n*hh**(2/3)
   return w*hh*2*bb/(aa+math.sqrt(aa*aa+4*cc*bb))
  cap=min(vol,head/inv,dt*flow(0));target=brentq(lambda x:x-dt*flow(x),0,cap,xtol=1e-16);v=np.zeros(len(a.area));v[i]=vol;v[j]=vr;acc=np.zeros(3);native=q.q69.q58.native();native(v,a.z,a.area,np.array([i],np.int64),np.array([j],np.int64),np.array([d]),np.array([w]),1,dt,p.nu,p.n,m.G,acc);debit=vol-v[i];eq('actual native interface root m3',debit,target,1e-12);eq('represented debit-credit m3',debit,v[j]-vr,1e-14);eq('native interface work J',acc[0]*m.G*m.RHO,m.G*m.RHO*(head*debit-.5*debit*debit*inv),1e-10)
# Smaller unequal rectangular cells, non-divisible power windows, actual phase/interface with gas.
z=np.array([[0.,0.,.12,.18],[0.,0.,.11,.16]]);a=m.Mesh(z,.23,.37,2,2);src=m.b.Ice(int(a.mapping[0,2]),float(a.z[a.mapping[0,2]])+1.5,.1,.4,100.,270.,.01);powers=[m.b.Power(.13,.73,3e5),m.b.Power(.91,1.31,2e5)];left=a.left
T=np.where(left,260.,280.);C=a.area*np.where(left,10000.,1000.);V=a.area*8.;RH=np.where(left,.6,.1)
for cut in (False,True):
 grid=m.Mesh(z,.23,.37,2,2,cut);r=m.simulate(grid,src,powers,2e5,2.,.17,.071,T,C,0.,0.,volume=V,RH=RH)
 for t in (.13,.73,.91,1.31):ck(any(x['t']==t for x in r['events']),'exact power boundary')
 for k,v in r['max_error'].items():eq('heldout '+k,v,0.,1e-8 if 'water' in k else 1e-6)
 end=r['rows'][-1];ck(end['cross_water_signed']==0 if cut else end['cross_water_signed']>0,'cut or connected finite boundary');eq('heldout left energy',r['fields']['E'][left].sum()-r['initial']['leftE'],end['cross_thermal_signed']+end['cross_hydro_signed']+end['inside_left_hydro'],1e-6)
# Archived raw field and independent energy/phase; exact common geometry source.
D=json.load(open('results.json'));path=Path('reference.npz');ck(sha(path)==D['checkpoint_sha'],'checkpoint')
for f,h in D['inputs'].items():ck(sha(P/f)==h,'dependency')
H=lambda T,k:float(q.q51.th.phase_enthalpy(T,k,q.PAR))
with np.load(path) as a:
 for name,c in D['cases'].items():
  f={k:a[name+'_'+k]for k in c['field_sha']};A=np.array(c['area']);z=np.array(c['bed']);left=np.array(c['left']);T=f['T'];C=np.array(c['capacity']);Vg=np.array(c['gas_volume']);T0=np.array(c['initial_T']);Md=15000.*Vg/(q.RD*T0);end=c['rows'][-1];s=end['source'];src=c['source']
  for k,h in c['field_sha'].items():ck(hashlib.sha256(f[k].astype('<f8').tobytes()).hexdigest()==h,'field SHA')
  eq('phase water mass',float(np.max(abs(f['W']-f['I']-f['L']-f['V']))),0.,1e-10)
  for i,t in enumerate(T):
   raw=(f['I'][i]*H(t,'ice') if f['I'][i] else 0)+(f['L'][i]*H(t,'liquid') if f['L'][i] else 0)+(C[i]+Md[i]*(q.PAR.cp-q.PAR.R))*(t-m.TM)+f['V'][i]*(H(t,'vapour')-q.RV*t)+.5*m.G*f['L'][i]**2/(m.RHO*A[i]);eq('archive raw cell E',raw,f['E'][i],.01)
   if Vg[i]>0 and f['L'][i]+f['I'][i]>1e-10:eq('archive saturation',f['V'][i],Vg[i]*float(q.q51.th.psat(t,'ice' if t<=m.TM else 'liquid'))/(q.RV*t),1e-10)
  final=float(f['E'].sum())+s['thermal_J']+s['hydro_J']+m.G*(src['bed_m']*s['water_kg']+float(np.dot(z,f['W'])))+end['Dsrc']+end['Dface']+end['bank'];eq('independent total E',final,c['initial']['E'],1e-6);eq('global W',float(f['W'].sum())+s['water_kg'],c['initial']['W'],1e-10)
  eq('boundary W',float(f['W'][left].sum())-c['initial']['leftW'],end['cross_water_signed'],1e-10);eq('boundary E',float(f['E'][left].sum())-c['initial']['leftE'],end['cross_thermal_signed']+end['cross_hydro_signed']+end['inside_left_hydro'],1e-6)
  for row in c['rows']:
   eq('bank',row['bank']+row['delivered'],c['bank'],1e-8);eq('native face work',row['Dface'],row['Dnative'],1e-8)
  if c['cut']:ck(end['cross_water_signed']==end['cross_water_gross']==end['cross_thermal_signed']==end['cross_hydro_signed']==0.,'closed interface')
  else:ck(end['cross_water_signed']>0 and end['cross_water_gross']>=abs(end['cross_water_signed']),'signed cross transport')
  for k,v in c['max_error'].items():eq(k,v,0.,1e-8 if 'water' in k else 1e-6)
  if 'actual_reference_L1' in c:
   for k,v in c['actual_reference_L1'].items():eq('actual Q80/Q86 reference '+k,v,0.,1e-6 if k=='E' else 1e-8)
for fn in [lambda:m.Mesh(np.zeros((3,4)),.2,.3,2,2),lambda:m.Mesh(np.zeros((4,4)),.2,.3,2,1),lambda:m.Mesh(np.zeros((4,4)),0,.3,2,2)]:
 try:fn();raise AssertionError('malformed accepted')
 except ValueError:checks+=1
Path('verification.json').write_text(json.dumps(dict(checks=checks,worst=worst),indent=2,sort_keys=True)+'\n');print(checks,worst)
