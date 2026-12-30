"""Conservative composite rectangular coarse/fine face graph with actual Q80/Q86 phase and Q74 source."""
from pathlib import Path
import sys,importlib.util,math
import numpy as np
from dataclasses import dataclass
HERE=Path(__file__).resolve().parent;P=HERE.parents[1]
def load(name,f):
 s=importlib.util.spec_from_file_location(name,P/f);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q=load('q94_q86','Q-86/model.py');b=q.q74;G=q.G;RHO=q.RHO;TM=q.TM

def hydro(L,A):return q.q80.hydro(L,A,G)
class Mesh:
 """Coarse rectangles are exact unions of base cells. Each shared physical
 segment belongs to one pair; width summed, distance between rectangle centers.
 Rectangular coordinates (not inferred geodesy). Greedy disjoint coloring.
 """
 def __init__(self,z,dx,dy,factor=1,split=None,cut=False):
  z=np.asarray(z,float)
  if z.ndim!=2 or min(z.shape)<1 or not np.all(np.isfinite(z)) or not all(math.isfinite(x)and x>0 for x in(dx,dy)) or type(factor)!=int or factor<1 or type(cut)!=bool:raise ValueError('geometry')
  ny,nx=z.shape;split=nx//2 if split is None else split
  if type(split)!=int or not 0<split<nx or split%factor or ny%factor:raise ValueError('interface alignment')
  self.base_shape=z.shape;self.dx=dx;self.dy=dy;self.split=split;self.factor=factor;self.cut=cut;self.mapping=np.full(z.shape,-1,dtype=np.int64);rect=[];beds=[];areas=[];left=[]
  for y in range(ny):
   for x in range(nx):
    if self.mapping[y,x]>=0:continue
    f=factor if x<split else 1;j=len(rect);self.mapping[y:y+f,x:x+f]=j;rect.append((x,x+f,y,y+f));beds.append(float(np.mean(z[y:y+f,x:x+f])));areas.append(f*f*dx*dy);left.append(x<split)
  self.rect=np.array(rect,dtype=np.int64);self.z=np.array(beds);self.z-=self.z.min();self.area=np.array(areas);self.left=np.array(left,bool);N=len(rect);self.shape=(1,N);self.valid=np.ones(self.shape,bool)
  self.base_z=z-z.min();self.segments={};edges={}
  for axis in (1,0):
   for y in range(ny-(axis==0)):
    for x in range(nx-(axis==1)):
     a=int(self.mapping[y,x]);c=int(self.mapping[y+(axis==0),x+(axis==1)])
     if a==c:continue
     # Orientation is base cardinal; pair order geometric left/below -> right/above.
     key=(a,c,axis);width=dy if axis==1 else dx
     self.segments[key]=self.segments.get(key,0)+1
     if cut and self.left[a]!=self.left[c]:continue
     aa,cc=self.rect[a],self.rect[c];distance=(aa[1]-aa[0]+cc[1]-cc[0])*dx/2 if axis==1 else (aa[3]-aa[2]+cc[3]-cc[2])*dy/2
     if key in edges:edges[key][1]+=width
     else:edges[key]=[distance,width]
  self.edges=tuple((a,c,axis,*v)for (a,c,axis),v in edges.items())
  self.interface_width=sum(w for a,c,axis,d,w in self.edges if self.left[a]!=self.left[c]);self.physical_interface_width=ny*dy
  if not math.isclose(self.interface_width,0. if cut else self.physical_interface_width,rel_tol=1e-14,abs_tol=1e-14):raise ValueError('incomplete interface')
  colors=[];used=[]
  if factor==1:
   # Exact same order and cardinal colors as Q48/Q80 regular reference.
   original=q.q48.Grid.rectangular(z,dx,dy)
   for a,c,d,w in original.colors:
    ok=~(self.left[a]!=self.left[c]) if cut else np.ones(len(a),bool);colors.append([(int(i),int(j),float(l),float(h)) for i,j,l,h in zip(a[ok],c[ok],d[ok],w[ok])])
  else:
   for a,c,axis,d,w in self.edges:
    index=next((k for k,s in enumerate(used)if a not in s and c not in s),len(used))
    if index==len(used):used.append(set());colors.append([])
    used[index].update((a,c));colors[index].append((a,c,d,w))
  self.colors=[];seen=set()
  for col in colors:
   arr=tuple(np.array([r[i]for r in col],dtype=np.int64 if i<2 else np.float64)for i in range(4));a,c,d,w=arr
   if np.unique(np.r_[a,c]).size!=2*len(a) or np.any(a<0)|np.any(c<0)|np.any(a>=N)|np.any(c>=N) or np.any(d<=0)|np.any(w<=0) or not np.all(np.isfinite(d+w)):raise ValueError('native face geometry')
   for i,j,h,k in zip(a,c,d,w):
    key=(int(i),int(j));
    if key in seen:raise ValueError('duplicate edge')
    seen.add(key)
   self.colors.append(arr)
  if seen!={(a,c)for a,c,axis,d,w in self.edges}:raise ValueError('face coverage')
  for a in (self.z,self.area,self.left,self.mapping,self.rect,self.valid,self.base_z,*(x for c in self.colors for x in c)):a.flags.writeable=False
 def aggregate(self,x):
  a=np.asarray(x,float)
  if a.shape!=self.base_shape or not np.all(np.isfinite(a)):raise ValueError('base field')
  return np.bincount(self.mapping.ravel(),weights=a.ravel(),minlength=len(self.area))
 def uniform(self,x):
  a=np.asarray(x,float)
  if a.shape!=self.base_shape:raise ValueError('base field')
  out=np.empty(len(self.area))
  for j,(x0,x1,y0,y1) in enumerate(self.rect):
   v=a[y0:y1,x0:x1];out[j]=v.flat[0]
   if np.any(v!=out[j]):raise ValueError('initial intensive state not uniform inside coarse cell')
  return out

def simulate(mesh,source,powers,bank,duration,thermal_dt,route_dt,T,C,Wliq,Wice,*,volume=None,dry_pressure=15000.,RH=0.,access=True,record=4):
 """Actual phase and native face calls, explicit per-interface conservative ledgers.
 No gas exchange horizontally. Every shared face swept once per color step.
 """
 if not isinstance(mesh,Mesh):raise ValueError('mesh')
 # Rebuild from validated base geometry before entering raw typed native ABI.
 mesh=Mesh(mesh.base_z,mesh.dx,mesh.dy,mesh.factor,mesh.split,mesh.cut)
 if not isinstance(source,b.Ice) or source.cell>=len(mesh.area) or mesh.left[source.cell] or not all(math.isfinite(x)for x in(bank,duration,thermal_dt,route_dt)) or not 0<=bank<=1e15 or min(duration,thermal_dt,route_dt)<=0 or duration/min(thermal_dt,route_dt)>1e6 or type(record)!=int or not 1<=record<=1000 or type(access)!=bool:raise ValueError('finite source/schedule')
 powers=tuple(powers)
 if any(not isinstance(x,b.Power) or x.end_s>duration for x in powers) or any(y.start_s<x.end_s for x,y in zip(powers,powers[1:])):raise ValueError('power')
 A=mesh.area;z=mesh.z;N=len(A)
 def arr(x):return np.broadcast_to(np.asarray(x,float),(N,)).copy()
 T,C,L,I=map(arr,(T,C,Wliq,Wice));Vg=arr(0. if volume is None else volume);pd=arr(dry_pressure);rh=arr(RH)
 if not all(np.all(np.isfinite(x))for x in(T,C,L,I,Vg,pd,rh)) or np.any((T<155)|(T>310)|(C<=0)|(L<0)|(I<0)|(Vg<0)|(pd<0)|(rh<0)|(rh>1.2)) or np.any((L>0)&(T<TM)) or np.any((I>0)&(T>TM)) or np.any((Vg>0)&(pd<=0)):raise ValueError('initial phase/gas')
 Md=pd*Vg/(q.RD*T);V=np.array([r*q.satmass(t,v) for r,t,v in zip(rh,T,Vg)]);W=L+I+V
 E=I*np.interp(T,q.q51.TICE,q.q51.HICE)+L*np.interp(T,q.q51.TLIQ,q.q51.HLIQ)+(C+Md*q.CVD)*(T-TM)+V*q.uv(T)+.5*G*L*L/(RHO*A)
 h=np.where(L>0,np.interp(T,q.q51.TLIQ,q.q51.HLIQ),0.);H=.5*G*L*L/(RHO*A);v=L/RHO;left=mesh.left;src=b.Packet(source,G);s0=src.state();W0=src.M+float(W.sum());leftW0=float(W[left].sum());leftE0=float(E[left].sum())
 def mech(s):return G*(source.bed_m*s['water_kg']+float(np.dot(z,W)))+s['hydro_J']+float(H.sum())
 mech0=mech(s0);thermal0=s0['thermal_J']+float(np.sum(E-H));bank0=bank;Dsrc=Dface=Dnative=Hsrc=Hp=heat=debit=gross=0.;crossW=crossGross=crossEn=crossHydro=insideLeftHydro=0.;rows=[];events=[];last=t=0.;step=0;native=q.q69.q58.native();p=q.q48.Friction()
 def eq(i,expected):
  nonlocal Hp
  if Vg[i]==0:T[i],L[i],h[i],H[i],th=q.q80.phase(W[i],E[i],C[i],A[i]);V[i]=0.;I[i]=W[i]-L[i]
  else:T[i],V[i],I[i],L[i],h[i],H[i],th=q.phase(W[i],E[i],C[i],A[i],Vg[i],Md[i],V[i],access,G)
  Hp+=H[i]-hydro(expected,A[i]);v[i]=L[i]/RHO
 def row():
  s=src.state();M=mech(s);therm=s['thermal_J']+float(np.sum(E-H));
  if np.any((W<0)|(L<0)|(I<0)|(V<0)) or np.max(abs(W-L-I-V))>1e-9:raise ValueError('finite phase')
  rows.append(dict(t=t,source=s,liquid=float(L.sum()),ice=float(I.sum()),vapor=float(V.sum()),water_error=s['water_kg']+float(W.sum())-W0,left_water=float(W[left].sum()),left_liquid=float(L[left].sum()),left_ice=float(I[left].sum()),left_vapor=float(V[left].sum()),cross_water_signed=crossW,cross_water_gross=crossGross,cross_thermal_signed=crossEn,cross_hydro_signed=crossHydro,inside_left_hydro=insideLeftHydro,left_water_error=float(W[left].sum())-leftW0-crossW,left_energy_error=float(E[left].sum())-leftE0-crossEn-crossHydro-insideLeftHydro,bank=bank,delivered=heat,source_debit=debit,Dsrc=Dsrc,Dface=Dface,Dnative=Dnative,Hsrc=Hsrc,Hp=Hp,gross=gross,thermal_error=therm+Hsrc+Hp-thermal0-heat,mechanical_error=M+Dsrc+Dface-mech0-Hsrc-Hp,total_error=M+therm+Dsrc+Dface+bank-mech0-thermal0-bank0))
 row()
 for i in range(N):eq(i,L[i])
 row();thermal=set([min(duration,j*thermal_dt)for j in range(1,math.ceil(duration/thermal_dt)+1)]+[p for f in powers for p in(f.start_s,f.end_s)if p>0]);rec=set(np.linspace(0,duration,record+1).tolist());targets=sorted({0.,duration,*thermal,*rec})
 for target in targets[1:]:
  while t<target:
   dt=min(route_dt,target-t)
   for a,c,d,w in(mesh.colors if step%2==0 else mesh.colors[::-1]):
    if not len(a):continue
    va=v[a].copy();vc=v[c].copy();acc=np.zeros(3);native(v,z,A,a,c,d,w,len(a),dt,p.nu,p.n,G,acc);Dnative+=float(acc[0])*G*RHO
    for k in np.flatnonzero((v[a]!=va)|(v[c]!=vc)):
     i,j=int(a[k]),int(c[k]);oi,oj=float(va[k]),float(vc[k]);s,r,oldv=(i,j,oi)if v[i]<oi else(j,i,oj);dm=(oldv-float(v[s]))*RHO
     if not 0<dm<=L[s]+1e-12*max(1.,L[s]):raise ValueError('mobile stock')
     dm=min(dm,float(L[s]));ls,lr=float(L[s]),float(L[r]);hs=hydro(ls,A[s])-hydro(ls-dm,A[s]);hr=hydro(lr+dm,A[r])-hydro(lr,A[r]);en=dm*h[s];D=G*(z[s]-z[r])*dm+hs-hr
     if D<-1e-10:raise ValueError('face work')
     if left[s]!=left[r]:
      sign=1 if left[r] else -1;crossW+=sign*dm;crossGross+=dm;crossEn+=sign*en;crossHydro+=hr if left[r] else -hs
     elif left[s]:insideLeftHydro+=hr-hs
     W[s]-=dm;W[r]+=dm;E[s]-=en+hs;E[r]+=en+hr;Dface+=D;gross+=dm;eq(s,ls-dm);eq(r,lr+dm)
   nt=target if dt==target-t else t+dt
   if nt<=t or step>=1000000+len(targets):raise ValueError('time stagnation')
   t=nt;step+=1
  if target in thermal:
   req=math.fsum(f.watts*max(0.,min(f.end_s,target)-max(f.start_s,last))for f in powers);last=target;got,dh=src.heat(req,bank);bank-=got;heat+=got;Hsrc+=dh
   before=src.state();i=source.cell;li=float(L[i]);r=src.release(mesh,v,True);dm=r['debit_kg']
   if dm>0:
    W[i]+=dm;E[i]+=r['carried_J']+hydro(li+dm,A[i])-hydro(li,A[i]);Hp+=src.state()['hydro_J']-(before['hydro_J']-r['hydro_release_J']);eq(i,li+dm)
   Dsrc+=r['diss_J'];debit+=dm;events.append(dict(t=t,heat=got,**r))
  if target in rec or target==duration:row()
 return dict(fields=dict(W=W,L=L,I=I,V=V,T=T,E=E),rows=rows,events=events,steps=step,initial=dict(W=W0,bank=bank0,E=mech0+thermal0+bank0,leftW=leftW0,leftE=leftE0),max_error={k:max(abs(r[k])for r in rows)for k in('water_error','left_water_error','left_energy_error','thermal_error','mechanical_error','total_error')})
