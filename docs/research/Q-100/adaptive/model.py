"""One-way conservative adaptive spatial refinement of actual Q94 thermal/air graph.
No coarsening, global DEM, saline chemistry, or atmospheric transport.
"""
from pathlib import Path
import sys,importlib.util,math,time
from dataclasses import replace
import numpy as np
HERE=Path(__file__).resolve().parent;P=HERE.parents[1]
s=importlib.util.spec_from_file_location('q100_q94',P/'Q-94/composite/model.py');q94=importlib.util.module_from_spec(s);sys.modules[s.name]=q94;s.loader.exec_module(q94)
q=q94.q;b=q94.b;G=q94.G;RHO=q94.RHO;TM=q94.TM;hydro=q94.hydro
class Mesh:
 """Validated rectangular tile partition in one fixed base-grid datum.
 Arbitrary nested split of Q94 coarse tiles; no diagonal or duplicate faces.
 """
 def __init__(self,z,dx,dy,rect,split,cut=False):
  z=np.asarray(z,float);rect=np.asarray(rect)
  if z.ndim!=2 or not np.all(np.isfinite(z)) or not all(math.isfinite(x)and x>0 for x in(dx,dy)) or rect.ndim!=2 or rect.shape[1]!=4 or not np.issubdtype(rect.dtype,np.integer) or type(split)!=int or not 0<split<z.shape[1] or type(cut)!=bool:raise ValueError('geometry')
  ny,nx=z.shape;self.base_z=np.array(z-z.min(),copy=True);self.base_shape=z.shape;self.dx=dx;self.dy=dy;self.split=split;self.cut=cut;self.rect=np.array(sorted(rect.tolist(),key=lambda r:(r[2],r[0])),np.int64);N=len(rect);self.mapping=np.full(z.shape,-1,np.int64);self.area=np.empty(N);self.z=np.empty(N);self.left=np.empty(N,bool)
  for i,(x0,x1,y0,y1) in enumerate(self.rect):
   if not 0<=x0<x1<=nx or not 0<=y0<y1<=ny or x0<split<x1 or np.any(self.mapping[y0:y1,x0:x1]>=0):raise ValueError('overlap, bounds or split')
   self.mapping[y0:y1,x0:x1]=i;self.area[i]=(x1-x0)*(y1-y0)*dx*dy;self.z[i]=float(np.mean(self.base_z[y0:y1,x0:x1]));self.left[i]=x1<=split
  if np.any(self.mapping<0):raise ValueError('coverage')
  self.shape=(1,N);self.valid=np.ones(self.shape,bool);edges={}
  for axis in (1,0):
   for y in range(ny-(axis==0)):
    for x in range(nx-(axis==1)):
     a=int(self.mapping[y,x]);c=int(self.mapping[y+(axis==0),x+(axis==1)])
     if a==c or cut and self.left[a]!=self.left[c]:continue
     key=(a,c,axis);width=dy if axis==1 else dx;aa,cc=self.rect[a],self.rect[c];distance=(aa[1]-aa[0]+cc[1]-cc[0])*dx/2 if axis==1 else(aa[3]-aa[2]+cc[3]-cc[2])*dy/2
     if key in edges:edges[key][1]+=width
     else:edges[key]=[distance,width]
  self.edges=tuple((a,c,axis,*v)for(a,c,axis),v in edges.items());self.interface_width=sum(w for a,c,axis,d,w in self.edges if self.left[a]!=self.left[c]);self.physical_interface_width=ny*dy
  if not math.isclose(self.interface_width,0. if cut else self.physical_interface_width,rel_tol=1e-14,abs_tol=1e-14):raise ValueError('interface width')
  colors=[];used=[]
  if N==ny*nx:
   # Bitwise regular Q94 ordering for all-fine state.
   original=q.q48.Grid.rectangular(self.base_z,dx,dy)
   for a,c,d,w in original.colors:
    ok=~(self.left[a]!=self.left[c]) if cut else np.ones(len(a),bool);colors.append([(int(i),int(j),float(l),float(h))for i,j,l,h in zip(a[ok],c[ok],d[ok],w[ok])])
  else:
   for a,c,axis,d,w in self.edges:
    k=next((k for k,s in enumerate(used)if a not in s and c not in s),len(used))
    if k==len(used):used.append(set());colors.append([])
    used[k].update((a,c));colors[k].append((a,c,d,w))
  self.colors=[];seen=set()
  for col in colors:
   arr=tuple(np.array([r[i]for r in col],dtype=np.int64 if i<2 else np.float64)for i in range(4));a,c,d,w=arr
   if np.unique(np.r_[a,c]).size!=2*len(a) or np.any(a<0)|np.any(c<0)|np.any(a>=N)|np.any(c>=N) or np.any(d<=0)|np.any(w<=0) or not np.all(np.isfinite(d+w)):raise ValueError('native face geometry')
   for i,j in zip(a,c):
    k=(int(i),int(j));
    if k in seen:raise ValueError('duplicate edge')
    seen.add(k)
   self.colors.append(arr)
  if seen!={(a,c)for a,c,axis,d,w in self.edges}:raise ValueError('face coverage')
  for arr in(self.base_z,self.rect,self.mapping,self.area,self.z,self.left,self.valid,*(x for c in self.colors for x in c)):arr.flags.writeable=False
 @classmethod
 def initial(cls,z,dx,dy,factor,split,cut=False):
  a=q94.Mesh(z,dx,dy,factor,split,cut);return cls(z,dx,dy,a.rect,split,cut)
 def agg(self,x):
  x=np.asarray(x,float)
  if x.shape!=self.base_shape or not np.all(np.isfinite(x)):raise ValueError('base extensive')
  return np.bincount(self.mapping.ravel(),weights=x.ravel(),minlength=len(self.area))
 def uniform(self,x):
  x=np.asarray(x,float);out=np.empty(len(self.area))
  if x.shape!=self.base_shape or not np.all(np.isfinite(x)):raise ValueError('base intensive')
  for i,(x0,x1,y0,y1) in enumerate(self.rect):
   v=x[y0:y1,x0:x1];out[i]=v.flat[0]
   if np.any(v!=out[i]):raise ValueError('nonuniform initial tile intensive')
  return out
 def refine(self,marked):
  marks=set(marked);rect=[]
  for i,(x0,x1,y0,y1) in enumerate(self.rect):
   if i not in marks:rect.append((x0,x1,y0,y1));continue
   if x1-x0<=1 and y1-y0<=1:raise ValueError('cannot split fine cell')
   xs=[x0,(x0+x1)//2,x1]if x1-x0>1 else[x0,x1];ys=[y0,(y0+y1)//2,y1]if y1-y0>1 else[y0,y1]
   for a,c in zip(xs,xs[1:]):
    for d,e in zip(ys,ys[1:]):rect.append((a,c,d,e))
  if marks-set(range(len(self.area))):raise ValueError('marked index')
  return Mesh(self.base_z,self.dx,self.dy,np.array(rect,np.int64),self.split,self.cut)
 def expand(self,x):
  # Extensive diagnostic uniform areal restriction (not recovered subgrid structure).
  a=np.asarray(x,float);count=np.bincount(self.mapping.ravel())
  return (a/count)[self.mapping]

def indicator(mesh,L,I,T,threshold=.02,thermal=1.,phase=.05):
 """Phase/wet-front marker in kg/m², K, and ice fraction; conditional controls.
 Mark coarse tiles only; no mandatory full refine or arbitrary missing mass.
 """
 if not all(math.isfinite(x)and x>0 for x in(threshold,thermal,phase)):raise ValueError('indicator')
 wet=L/mesh.area;cond=(L+I)/mesh.area;f=np.divide(I,L+I,out=np.zeros_like(I),where=L+I>0);coarse=(mesh.rect[:,1]-mesh.rect[:,0])*(mesh.rect[:,3]-mesh.rect[:,2])>1
 marked=set(np.flatnonzero(coarse&(cond>=threshold)&(f>=phase)&(f<=1-phase)).tolist())
 for a,c,axis,d,w in mesh.edges:
  if max(cond[a],cond[c])>=threshold and (abs(T[a]-T[c])>=thermal or abs(f[a]-f[c])>=phase or abs(wet[a]-wet[c])>=threshold):
   if coarse[a]:marked.add(a)
   if coarse[c]:marked.add(c)
 return sorted(marked)

def remap(old,new,ext,intensive):
 """Exact areal partition of each old tile to its children. No re-equilibration
 or new source. Geometric hydro and bed PE preserved for uniform parent density.
 """
 if old.base_shape!=new.base_shape or old.dx!=new.dx or old.dy!=new.dy or old.split!=new.split or old.cut!=new.cut or not np.array_equal(old.base_z,new.base_z):raise ValueError('remap geometry')
 if set(ext)!=set(('W','E','C','L','I','V','Vg','Md')) or set(intensive)!=set(('T','h')):raise ValueError('remap fields')
 if any(np.any(np.asarray(ext[k])<0)for k in ('W','C','L','I','V','Vg','Md')) or np.any(np.asarray(ext['C'])<=0) or np.max(abs(ext['W']-ext['L']-ext['I']-ext['V']))>1e-9:raise ValueError('remap phase stock')
 parents=[]
 for x0,x1,y0,y1 in new.rect:
  p=old.mapping[y0:y1,x0:x1];j=int(p.flat[0])
  if np.any(p!=j):raise ValueError('coarsening not supported')
  parents.append(j)
 parents=np.array(parents,np.int64);frac=new.area/old.area[parents];check=np.bincount(parents,weights=frac,minlength=len(old.area))
 if np.max(abs(check-1))>1e-14:raise ValueError('parent fraction')
 out={};ints={};err={}
 for k,a in ext.items():
  a=np.asarray(a,float)
  if a.shape!=old.area.shape or not np.all(np.isfinite(a)):raise ValueError('extensive shape')
  r=a[parents]*frac;out[k]=r;err[k]=float(np.max(abs(np.bincount(parents,weights=r,minlength=len(a))-a)))
 for k,a in intensive.items():
  a=np.asarray(a,float)
  if a.shape!=old.area.shape or not np.all(np.isfinite(a)):raise ValueError('intensive shape')
  ints[k]=a[parents].copy()
 H0=.5*G*ext['L']**2/(RHO*old.area);H1=.5*G*out['L']**2/(RHO*new.area);bed0=G*old.z*ext['W'];bed1=G*new.z*out['W']
 err['hydro']=float(np.max(abs(np.bincount(parents,weights=H1,minlength=len(H0))-H0)));err['basePE']=float(np.max(abs(np.bincount(parents,weights=bed1,minlength=len(bed0))-bed0)))
 if max(err.values())>1e-7:raise ValueError('conservative remap residual')
 return out,ints,err,parents

def simulate(mesh,source,source_ij,powers,bank,duration,thermal_dt,route_dt,T,C,Wliq,Wice,*,volume=None,dry_pressure=15000.,RH=0.,access=True,record=4,adaptive=False,adapt_dt=5.,threshold=.02,thermal_indicator=1.,phase_indicator=.05,retain_raw=True):
 if not isinstance(mesh,Mesh):raise ValueError('mesh')
 mesh=Mesh(mesh.base_z,mesh.dx,mesh.dy,mesh.rect,mesh.split,mesh.cut)
 if not isinstance(source,b.Ice) or source.cell>=len(mesh.area) or mesh.left[source.cell] or int(mesh.mapping[source_ij])!=source.cell or not all(math.isfinite(x)for x in(bank,duration,thermal_dt,route_dt,adapt_dt)) or not 0<=bank<=1e15 or min(duration,thermal_dt,route_dt,adapt_dt)<=0 or duration/min(thermal_dt,route_dt,adapt_dt)>1e6 or type(record)!=int or not 1<=record<=1000 or type(access)!=bool or type(adaptive)!=bool or type(retain_raw)!=bool:raise ValueError('finite source/schedule')
 powers=tuple(powers)
 if any(not isinstance(x,b.Power) or x.end_s>duration for x in powers) or any(y.start_s<x.end_s for x,y in zip(powers,powers[1:])):raise ValueError('power')
 A=mesh.area;z=mesh.z;N=len(A)
 def arr(x):return np.broadcast_to(np.asarray(x,float),(N,)).copy()
 T,C,L,I=map(arr,(T,C,Wliq,Wice));Vg=arr(0. if volume is None else volume);pd=arr(dry_pressure);rh=arr(RH)
 if not all(np.all(np.isfinite(x))for x in(T,C,L,I,Vg,pd,rh)) or np.any((T<155)|(T>310)|(C<=0)|(L<0)|(I<0)|(Vg<0)|(pd<0)|(rh<0)|(rh>1.2)) or np.any((L>0)&(T<TM)) or np.any((I>0)&(T>TM)) or np.any((Vg>0)&(pd<=0)):raise ValueError('initial phase/gas')
 Md=pd*Vg/(q.RD*T);V=np.array([r*q.satmass(t,v)for r,t,v in zip(rh,T,Vg)]);W=L+I+V
 E=I*np.interp(T,q.q51.TICE,q.q51.HICE)+L*np.interp(T,q.q51.TLIQ,q.q51.HLIQ)+(C+Md*q.CVD)*(T-TM)+V*q.uv(T)+.5*G*L*L/(RHO*A);h=np.where(L>0,np.interp(T,q.q51.TLIQ,q.q51.HLIQ),0.);H=.5*G*L*L/(RHO*A);v=L/RHO;left=mesh.left;src=b.Packet(source,G);s0=src.state();W0=src.M+float(W.sum());leftW0=float(W[left].sum());leftE0=float(E[left].sum())
 def mech(s):return G*(src.ice.bed_m*s['water_kg']+float(np.dot(z,W)))+s['hydro_J']+float(H.sum())
 mech0=mech(s0);thermal0=s0['thermal_J']+float(np.sum(E-H));bank0=bank;Dsrc=Dface=Dnative=Hsrc=Hp=heat=debit=gross=0.;crossW=crossGross=crossEn=crossHydro=insideLeftHydro=0.;rows=[];events=[];regrids=[];remap_raw=[];last=t=0.;step=0;native=q.q69.q58.native();p=q.q48.Friction();face_visits=phase_calls=0;clock=time.process_time()
 def eq(i,expected):
  nonlocal Hp,phase_calls
  phase_calls+=1
  if Vg[i]==0:T[i],L[i],h[i],H[i],th=q.q80.phase(W[i],E[i],C[i],A[i]);V[i]=0.;I[i]=W[i]-L[i]
  else:T[i],V[i],I[i],L[i],h[i],H[i],th=q.phase(W[i],E[i],C[i],A[i],Vg[i],Md[i],V[i],access,G)
  Hp+=H[i]-hydro(expected,A[i]);v[i]=L[i]/RHO
 def adapt():
  nonlocal mesh,A,z,left,W,E,T,C,L,I,V,Vg,Md,H,h,v
  marks=indicator(mesh,L,I,T,threshold,thermal_indicator,phase_indicator)
  if not marks:return
  old=mesh;new=old.refine(marks);before=int(src.ice.cell);newcell=int(new.mapping[source_ij]);oldleft=old.left;Wl=float(W[oldleft].sum());El=float(E[oldleft].sum())
  ext=dict(W=W,E=E,C=C,L=L,I=I,V=V,Vg=Vg,Md=Md);ints0=dict(T=T,h=h);out,ints,err,parent=remap(old,new,ext,ints0)
  if retain_raw:remap_raw.append(dict(**{'old_'+k:a.copy()for k,a in {**ext,**ints0}.items()},**{'new_'+k:a.copy()for k,a in {**out,**ints}.items()},old_area=old.area.copy(),new_area=new.area.copy(),old_z=old.z.copy(),new_z=new.z.copy(),parent=parent.copy()))
  mesh=new;A=mesh.area;z=mesh.z;left=mesh.left;W,E,C,L,I,V,Vg,Md=(out[k]for k in('W','E','C','L','I','V','Vg','Md'));T,h=(ints[k]for k in('T','h'));H=.5*G*L*L/(RHO*A);v=L/RHO
  src.ice=replace(src.ice,cell=newcell)
  err['leftW']=abs(float(W[left].sum())-Wl);err['leftE']=abs(float(E[left].sum())-El)
  regrids.append(dict(t=t,old_cells=len(old.area),new_cells=len(mesh.area),marked=len(marks),old_faces=len(old.edges),new_faces=len(mesh.edges),parent=parent.tolist(),old_rect=old.rect.tolist(),new_rect=mesh.rect.tolist(),errors=err,source_old=before,source_new=newcell))
 def row():
  s=src.state();M=mech(s);therm=s['thermal_J']+float(np.sum(E-H));
  if np.any((W<0)|(L<0)|(I<0)|(V<0)) or np.max(abs(W-L-I-V))>1e-9:raise ValueError('finite phase')
  rows.append(dict(t=t,cells=len(A),faces=len(mesh.edges),source=s,liquid=float(L.sum()),ice=float(I.sum()),vapor=float(V.sum()),water_error=s['water_kg']+float(W.sum())-W0,left_water=float(W[left].sum()),left_liquid=float(L[left].sum()),left_ice=float(I[left].sum()),left_vapor=float(V[left].sum()),cross_water_signed=crossW,cross_water_gross=crossGross,cross_thermal_signed=crossEn,cross_hydro_signed=crossHydro,inside_left_hydro=insideLeftHydro,left_water_error=float(W[left].sum())-leftW0-crossW,left_energy_error=float(E[left].sum())-leftE0-crossEn-crossHydro-insideLeftHydro,bank=bank,delivered=heat,source_debit=debit,Dsrc=Dsrc,Dface=Dface,Dnative=Dnative,Hsrc=Hsrc,Hp=Hp,gross=gross,thermal_error=therm+Hsrc+Hp-thermal0-heat,mechanical_error=M+Dsrc+Dface-mech0-Hsrc-Hp,total_error=M+therm+Dsrc+Dface+bank-mech0-thermal0-bank0))
 row()
 for i in range(N):eq(i,L[i])
 row();thermal=set([min(duration,j*thermal_dt)for j in range(1,math.ceil(duration/thermal_dt)+1)]+[p for f in powers for p in(f.start_s,f.end_s)if p>0]);rec=set(np.linspace(0,duration,record+1).tolist());adapt_times=set([min(duration,j*adapt_dt)for j in range(1,math.ceil(duration/adapt_dt)+1)]);targets=sorted({0.,duration,*thermal,*rec,*adapt_times})
 if adaptive:adapt()
 for target in targets[1:]:
  while t<target:
   dt=min(route_dt,target-t)
   for a,c,d,w in(mesh.colors if step%2==0 else mesh.colors[::-1]):
    if not len(a):continue
    face_visits+=len(a);va=v[a].copy();vc=v[c].copy();acc=np.zeros(3);native(v,z,A,a,c,d,w,len(a),dt,p.nu,p.n,G,acc);Dnative+=float(acc[0])*G*RHO
    for k in np.flatnonzero((v[a]!=va)|(v[c]!=vc)):
     i,j=int(a[k]),int(c[k]);oi,oj=float(va[k]),float(vc[k]);s,r,oldv=(i,j,oi)if v[i]<oi else(j,i,oj);dm=(oldv-float(v[s]))*RHO
     if not 0<dm<=L[s]+1e-12*max(1.,L[s]):raise ValueError('mobile stock')
     dm=min(dm,float(L[s]));ls,lr=float(L[s]),float(L[r]);hs=hydro(ls,A[s])-hydro(ls-dm,A[s]);hr=hydro(lr+dm,A[r])-hydro(lr,A[r]);en=dm*h[s];D=G*(z[s]-z[r])*dm+hs-hr
     if D<-1e-10:raise ValueError('face work')
     if left[s]!=left[r]:sign=1 if left[r] else -1;crossW+=sign*dm;crossGross+=dm;crossEn+=sign*en;crossHydro+=hr if left[r] else -hs
     elif left[s]:insideLeftHydro+=hr-hs
     W[s]-=dm;W[r]+=dm;E[s]-=en+hs;E[r]+=en+hr;Dface+=D;gross+=dm;eq(s,ls-dm);eq(r,lr+dm)
   nt=target if dt==target-t else t+dt
   if nt<=t or step>=1000000+len(targets):raise ValueError('time stagnation')
   t=nt;step+=1
  if target in thermal:
   req=math.fsum(f.watts*max(0.,min(f.end_s,target)-max(f.start_s,last))for f in powers);last=target;got,dh=src.heat(req,bank);bank-=got;heat+=got;Hsrc+=dh
   before=src.state();i=src.ice.cell;li=float(L[i]);r=src.release(mesh,v,True);dm=r['debit_kg']
   if dm>0:
    W[i]+=dm;E[i]+=r['carried_J']+hydro(li+dm,A[i])-hydro(li,A[i]);Hp+=src.state()['hydro_J']-(before['hydro_J']-r['hydro_release_J']);eq(i,li+dm)
   Dsrc+=r['diss_J'];debit+=dm;events.append(dict(t=t,heat=got,**r))
  if adaptive and (target in adapt_times or target in thermal):adapt()
  if target in rec or target==duration:row()
 return dict(mesh=mesh,fields=dict(W=W,L=L,I=I,V=V,T=T,E=E,C=C,Vg=Vg,Md=Md),rows=rows,events=events,regrids=regrids,remap_raw=remap_raw,steps=step,face_visits=face_visits,phase_calls=phase_calls,CPU_s=time.process_time()-clock,initial=dict(W=W0,bank=bank0,E=mech0+thermal0+bank0,leftW=leftW0,leftE=leftE0),max_error={k:max(abs(r[k])for r in rows)for k in('water_error','left_water_error','left_energy_error','thermal_error','mechanical_error','total_error')})
