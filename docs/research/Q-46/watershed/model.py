"""Offline geometry, finite packet control. No canonical input output except verified read-only terrain."""
import heapq,math,time,resource
import numpy as np
from scipy.optimize import brentq
R=3396190.
DIRS=((-1,0),(-1,1),(0,1),(1,1),(1,0),(1,-1),(0,-1),(-1,-1))

def geom(shape,bounds):
 h,w=shape;west,east,north,south=[bounds[k] for k in ('west','east','north','south')]
 lat=np.linspace(north,south,h,endpoint=False)-(north-south)/(2*h)
 dy=R*math.radians((north-south)/h);dx0=R*math.radians((east-west)/w)
 area=R*dx0*(np.sin(np.radians(lat)+dy/(2*R))-np.sin(np.radians(lat)-dy/(2*R)))
 return lat,dy,dx0,np.broadcast_to(area[:,None],shape).copy()

def graph(z,valid):
 h,w=z.shape;n=h*w
 ids=np.arange(n,dtype=np.int32).reshape(h,w)
 padded=np.pad(ids,1,constant_values=-1);vpad=np.pad(valid,1,constant_values=False)
 nb=np.stack([padded[1+i:1+i+h,1+j:1+j+w].ravel() for i,j in DIRS],axis=-1)
 good=np.stack([vpad[1+i:1+i+h,1+j:1+j+w].ravel() for i,j in DIRS],axis=-1)
 nb[~good]=-1
 nb[~valid.ravel()]=-1
 return nb,np.any(nb<0,axis=1)&valid.ravel()

def flood(z,nb,boundary,valid):
 """Priority-flood from every crop edge and unknown contact; minimax to boundary."""
 h,w=z.shape;z=z.ravel();n=z.size
 filled=np.full(n,np.nan);parent=np.full(n,-1,np.int32);rank=np.full(n,-1,np.int32)
 seen=~valid.ravel().copy();heap=[]
 for i in np.flatnonzero(boundary):
  i=int(i);seen[i]=True;filled[i]=z[i];heap.append((float(z[i]),i))
 heapq.heapify(heap);order=[]
 while heap:
  lev,i=heapq.heappop(heap);rank[i]=len(order);order.append(i)
  for j in nb[i]:
   if j>=0 and not seen[j]:
    seen[j]=True;filled[j]=max(lev,z[j]);parent[j]=i;heapq.heappush(heap,(float(filled[j]),int(j)))
 if not np.all(seen):raise ValueError('unreachable valid terrain')
 return filled,parent,np.asarray(order,np.int32),rank

def slopes(z,nb,lat,dy,dx0,w,boundary):
 row=np.arange(z.size)//w
 slope=np.zeros(nb.shape,np.float32)
 for e,(i,j) in enumerate(DIRS):
  good=(nb[:,e]>=0)&~boundary
  a=np.flatnonzero(good);b=nb[a,e]
  dist=np.hypot(dy*i,dx0*j*np.cos(np.radians((lat[row[a]]+lat[row[b]])/2)))
  slope[a,e]=np.maximum(0,(z[a]-z[b])/dist)
 return slope

def single_route(slope,nb,default,boundary):
 best=np.argmax(slope,axis=1);idx=np.arange(len(best));route=np.where(slope[idx,best]>0,nb[idx,best],default).astype(np.int32)
 route[boundary]=-1
 return route

def acc_single(route,order,area,valid):
 acc=np.where(valid,area,0.).ravel().copy()
 for i in order[::-1]:
  j=route[i]
  if j>=0:acc[j]+=acc[i]
 return acc

def acc_multi(slope,nb,parent,order,area,valid,power=1.1):
 """MFD illustration, slope^power, NOT Tarboton D-infinity."""
 weights=np.power(slope.astype(np.float64),power);s=weights.sum(1)
 for e in range(8):
  np.divide(weights[:,e],s,where=s>0,out=weights[:,e])
 acc=np.where(valid,area,0.).ravel().copy()
 for i in order[::-1]:
  if s[i]>0:
   for j,w in zip(nb[i],weights[i]):
    if w:acc[j]+=acc[i]*w
  elif parent[i]>=0:acc[parent[i]]+=acc[i]
 return acc

def raw_basins(z,nb,boundary,route,order,area,valid):
 """Unfilled strict-downhill sinks; lowest saddle across catchment divide.
    Not a depression hierarchy: stop before crossing FIRST saddle to other drainage.
 """
 z=z.ravel();a=area.ravel();n=z.size;root=np.full(n,-1,np.int32)
 for i in order:
  j=route[i];root[i]=i if j<0 else root[j]
 spill=np.full(n,np.inf)
 for e in range(8):
  i=np.flatnonzero((nb[:,e]>=0)&valid.ravel());j=nb[i,e];diff=root[i]!=root[j];i=i[diff];j=j[diff]
  np.minimum.at(spill,root[i],np.maximum(z[i],z[j]))
 roots=np.flatnonzero((route<0)&valid.ravel());internal=roots[~boundary[roots]]
 # boundary and unresolved flat-label saddles not called closed reservoirs
 depths=np.zeros(n);g=np.flatnonzero(valid.ravel());r=root[g]
 usable=~boundary[r]&np.isfinite(spill[r]);depths[g[usable]]=np.maximum(0,spill[r[usable]]-z[g[usable]])
 cap=np.zeros(n);np.add.at(cap,root[g],depths[g]*a[g])
 basin_area=np.zeros(n);np.add.at(basin_area,root[g],a[g])
 return root,spill,cap,basin_area,internal

def packet(z,area,root,spill,cap,source,water_m3,temperature_C,liquidus_C=0.,loss_m3=0.):
 """Static mass accounting up to first saddle, no hydrodynamic time.
    Packet explicitly supplied at one cell; temperature and aggregate loss inputs only.
 """
 if not all(map(math.isfinite,(water_m3,temperature_C,liquidus_C,loss_m3))) or min(water_m3,loss_m3)<0 or loss_m3>water_m3:raise ValueError('packet')
 z=z.ravel();area=area.ravel();r=int(root[source])
 if r<0:raise ValueError('source outside valid DEM')
 remaining=water_m3-loss_m3
 if temperature_C<liquidus_C:
  return dict(input_m3=water_m3,specified_loss_m3=loss_m3,frozen_unrouted_m3=remaining,retained_m3=0.,unresolved_m3=0.,level_m=None,wetted_area_m2=0.)
 if not math.isfinite(spill[r]) or cap[r]<=0:
  return dict(input_m3=water_m3,specified_loss_m3=loss_m3,frozen_unrouted_m3=0.,retained_m3=0.,unresolved_m3=remaining,level_m=None,wetted_area_m2=0.)
 # all cells below first saddle inside raw root catchment connect along non-increasing terrain to root.
 ix=np.flatnonzero((root==r)&(z<spill[r]));zz=z[ix];aa=area[ix]
 lo=float(z[r]);hi=float(spill[r]-lo);offsets=zz-lo
 def volume(level):return float(np.sum(aa*np.maximum(0,level-offsets)))
 hold=min(remaining,cap[r]);
 if hold==0:level=0.
 elif hold>=cap[r]:level=hi
 else:level=brentq(lambda x:volume(x)-hold,0,hi,xtol=1e-16)
 return dict(input_m3=water_m3,specified_loss_m3=loss_m3,frozen_unrouted_m3=0.,retained_m3=hold,unresolved_m3=remaining-hold,level_m=lo+level,level_above_basin_min_m=level,wetted_area_m2=float(aa[offsets<level].sum()),reconstructed_m3=volume(level))

def analyze(z,valid,bounds,multi=True):
 clock=time.perf_counter();z=np.asarray(z,float);valid=np.asarray(valid,bool)&np.isfinite(z);h,w=z.shape
 lat,dy,dx0,area=geom(z.shape,bounds);nb,boundary=graph(z,valid)
 filled,parent,order,rank=flood(z,nb,boundary,valid)
 sf=slopes(filled,nb,lat,dy,dx0,w,boundary)
 d8=single_route(sf,nb,parent,boundary)
 good=np.flatnonzero(d8>=0);assert np.all(rank[d8[good]]<rank[good])
 ac=acc_single(d8,order,area,valid)
 mf=acc_multi(sf,nb,parent,order,area,valid) if multi else ac.copy()
 del sf
 # raw no fill: only strict downslope; every flat cell without lower neighbor is a potential numerical sink.
 ro=np.flatnonzero(valid.ravel());raworder=ro[np.argsort(z.ravel()[ro],kind='stable')]
 sr=slopes(z.ravel(),nb,lat,dy,dx0,w,boundary)
 raw=single_route(sr,nb,np.full(z.size,-1,np.int32),boundary);del sr
 rc=acc_single(raw,raworder,area,valid)
 root,spill,cap,ba,sinks=raw_basins(z,nb,boundary,raw,raworder,area,valid)
 d=np.where(valid.ravel(),filled-z.ravel(),0.);a=area.ravel();total=float(a[valid.ravel()].sum())
 center=(h//2)*w+w//2;cr=int(root[center])
 flatz=z.ravel()
 # PF exit trace; crop edge is not a true ocean or external route.
 def trace(route,i):
  n=0;distance=0.;source=i
  while i>=0 and route[i]>=0:
   j=int(route[i]);iy,ix=divmod(i,w);jy,jx=divmod(j,w);distance+=math.hypot(dy*(iy-jy),dx0*(ix-jx)*math.cos(math.radians((lat[iy]+lat[jy])/2)));n+=1;i=j
  return dict(steps=n,length_km=distance/1e3,end=list(divmod(int(i),w)),end_z_m=float(flatz[i]),source_z_m=float(flatz[source]),is_crop_boundary=bool(boundary[i]))
 pos=sinks[cap[sinks]>0]
 largest=int(pos[np.argmax(cap[pos])]) if len(pos) else -1
 pk=[]
 if largest>=0:
  # absolute finite packets (no multiplication from IX kg/m² to all cells)
  for f in (0.,.1,1.,2.):
   pk.append(packet(z,area,root,spill,cap,largest,cap[largest]*f,5.))
  pk.append(packet(z,area,root,spill,cap,largest,cap[largest]*.5,-4.))
  pk.append(packet(z,area,root,spill,cap,largest,cap[largest]*.5,5.,loss_m3=cap[largest]*.25))
  # exact one 1 m² thought-experiment stock 10 kg, no redistribution assumptions implied.
  pk.append(packet(z,area,root,spill,cap,largest,0.01,5.))
 for x in pk:assert abs(x['input_m3']-sum(x[k] for k in ('specified_loss_m3','frozen_unrouted_m3','retained_m3','unresolved_m3')))<1e-7*max(1,x['input_m3'])
 ao=float(ac[boundary].sum());mo=float(mf[boundary].sum());assert abs(ao-total)<1e-10*total and abs(mo-total)<1e-10*total
 rawexit=float(rc[boundary].sum());rawsink=float(rc[sinks].sum());assert abs(rawexit+rawsink-total)<1e-10*total
 metr=dict(shape=list(z.shape),valid_cells=int(valid.sum()),area_km2=total/1e6,cap_to_crop_m3=float(np.sum(a*d)),depth_max_m=float(d.max()),depth_ge_5m_area_km2=float(a[d>=5].sum()/1e6),raw_sinks=int(len(sinks)),raw_positive_first_saddle_basins=int(len(pos)),raw_area_crop_fraction=rawexit/total,raw_area_sink_fraction=rawsink/total,
  D8_max_acc_km2=float(ac.max()/1e6),MFD_max_acc_km2=float(mf.max()/1e6),outlet_D8_MFD_L1_fraction=float(np.sum(np.abs(ac[boundary]-mf[boundary]))/total),area_residual_D8_m2=ao-total,area_residual_MFD_m2=mo-total,
  center_raw=trace(raw,center) if cr>=0 else None,center_filled=trace(d8,center) if cr>=0 else None,
  largest_local_basin=None if largest<0 else dict(cell=list(divmod(largest,w)),minimum_elevation_m=float(flatz[largest]),first_saddle_m=float(spill[largest]),capacity_m3=float(cap[largest]),catchment_km2=float(ba[largest]/1e6),packets=pk),
  seconds=time.perf_counter()-clock,process_peak_RSS_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
  runtime_route_int32_bytes=int(d8.nbytes),runtime_depth_float32_bytes=int(d.nbytes/2))
 arrays=dict(z=z,filled=filled.reshape(z.shape),depth=d.reshape(z.shape),d8=d8.reshape(z.shape),raw=raw.reshape(z.shape),acc=ac.reshape(z.shape),mfd=mf.reshape(z.shape),area=area,valid=valid,root=root.reshape(z.shape),spill=spill,cap=cap)
 return metr,arrays
