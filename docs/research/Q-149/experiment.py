from model import *
import zipfile,io,json,glob
def arch(name,ar):
 path=P/name
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as zz:
  for k,v in sorted(ar.items()):
   b=io.BytesIO();np.save(b,np.asarray(v),allow_pickle=False);zi=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));zi.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(zi,b.getvalue())
 assert path.stat().st_size<800000
 return dict(file=name,bytes=path.stat().st_size,sha256=sha(path))

def evidence():
 out=[]
 for c in ('held','pericold','aphe','peri'):
  f=D/'Q-132'/f'{c}-cumulative.npz';a=np.load(f);samples=[]
  for file in sorted((D/'Q-132').glob(c+'-stage*.npz')):
   b=np.load(file);samples.append(dict(file=file.name,SHA=sha(file),time=float(b['record'][1]+.5*b['record'][0]),dt=float(b['record'][0]),values=b['ice_settled'][[83,228]].tolist(),evap=b['evaporated'][[83,228]].tolist(),dep=b['deposited'][[83,228]].tolist()))
  for site,j,shift in [('valles',83,(0,0)),('hellas',228,(2,-2))]:
   fp=q116.footprint(site,shift=shift);area=fp['A'].sum();col=float(a['I_ice_settled'][j]);out.append(dict(case=c,site=site,parent=j,file=f.name,SHA=sha(f),areaM2=float(area),cumulativeIceColumnKgM2=col,cumulativeUniformIceKg=float(col*area),cumulativeUniformVapourEvapKg=float(a['I_evaporated'][j]*area),cumulativeUniformVapourDepKg=float(a['I_deposited'][j]*area),cumulativeCondensateEnergyJ=float(a['I_condensate_energy'][j]*area),openingAirCol=a['initial_q'][j,:,5].tolist(),closingAirCol=a['final_q'][j,:,5].tolist(),closingSuspendedIceCol=(a['final_q'][j,:,5]-a['final_q'][j,:,6]-a['final_q'][j,:,7]).tolist(),sampled=samples))
 kin=[]
 for file in sorted((D/'Q-138').glob('*-step*.npz')):
  a=np.load(file);kin.append(dict(file=file.name,SHA=sha(file),time=float(a['record'][1]+.5*a['record'][0]),vallesHellasIceColumn=a['ice_settled'][[83,228]].tolist(),vallesHellasVapourEvapColumn=a['evaporated'][[83,228]].tolist()))
 summaries=[]
 for file in sorted((D/'Q-138').glob('*-summary.npz')):
  a=np.load(file);idx=[83,228];J=json.load(open(file.with_name(file.name.replace('-summary.npz','.json'))))
  summaries.append(dict(file=file.name,SHA=sha(file),openingWaterCols=a['q0'][idx,:,5].tolist(),finalWaterCols=a['q'][idx,:,5].tolist(),finalIceCols=(a['q'][idx,:,5]-a['q'][idx,:,6]-a['q'][idx,:,7]).tolist(),netGroundColumn=(a['s'][idx,0]-a['s0'][idx,0]).tolist(),acceptedSteps=len(a['stats']),grossNotRecoverable=True))
 return dict(q132=out,q138sampled=kin,q138summaries=summaries)

def run(label,case='held',site='hellas',active=False,warm=False,contact=True,settle=True,route_on=True,dt=60.,steps=8):
 x=opening(case,site,active,warm);q,s,T,I,L=[x[k].copy()for k in('q','s','T','I','L')];tag=np.zeros_like(T);e=x['extraE'];jg=x['extraJ'];m=x['m'];fp=x['fp'];j=fp['parent'];A=m.area;a=fp['A'];inactive=x['inactive'];bank=x['bank'];orig=x['bank0'];B0=base.book(q,s,x['z'],m,T,I,L,x['C'],fp,OMEGA,e,jg);W0=(I+L).sum(dtype=np.longdouble);series=[];archives=[];terrain=0.;fall=0.;ev=0.;dep=0.;tagEvap=0.;gross=0.
 openingAr=dict(q0=q,s0=s,T0=T,I0=I,L0=L,C=x['C'],A=a,z=fp['z'],parentArea=A,parentZ=x['z'],parentXYZ=m.xyz,bank0=orig,bank=bank,selected=x['selected'],inactiveI=x['inactiveI'],inactiveL=x['inactiveL'],openingShare=x['openingShare'],book0=np.asarray(B0,float),openingQ132Book=x['openingQ132Book'],openingExtra=np.array([float(e),float(jg)]));archives.append(arch(label+'-opening.npz',openingAr))
 failure=None
 for n in range(steps):
  try:qn,sn,Tn,In,Ln,tn,en,jn,r,ar=step(q,s,T,I,L,tag,x,dt,contact,settle,route_on,e,jg)
  except (ValueError,RuntimeError,ArithmeticError)as err:
   failure=dict(step=n,message=str(err),type=type(err).__name__);print('REJECT',label,n,failure,flush=True);break
  q,s,T,I,L,tag,e,jg=qn,sn,Tn,In,Ln,tn,en,jn;terrain+=r['terrainTorque'];fall+=r['ground']['fineActualIceKg'];ev+=r['contactEvapKg'];dep+=r['contactDepKg'];tagEvap+=r['tagEvaporatedKg'];gross+=r['route']['grossKg']
  book=base.book(q,s,x['z'],m,T,I,L,x['C'],fp,OMEGA,e,jg);res=book-B0;res[3]-=np.longdouble(terrain);rel=np.asarray(abs(res)/np.maximum(1.,abs(B0)),float)
  if max(rel)>2e-11 or abs(float((I+L).sum(dtype=np.longdouble)-W0)-fall+ev-dep)>1e-6 or abs(tag.sum()+tagEvap-fall)>1e-6:raise ArithmeticError(('full cumulative mass/J book',rel,tag.sum(),tagEvap,fall))
  r.update(cumulativeBookResidual=np.asarray(res,float).tolist(),cumulativeRelative=rel.tolist(),fineIceKg=float(I.sum()),fineLiquidKg=float(L.sum()),fineWaterKg=float((I+L).sum()),maxFilmM=float(np.max(L/(1000*a))),minGroundK=float(T.min()),maxGroundK=float(T.max()),cumulativeIceKg=fall,cumulativeEvapKg=ev,cumulativeVapourDepKg=dep,cumulativeTagEvapKg=tagEvap,cumulativeGrossKg=gross)
  ar.update(postRouteBook=np.asarray(book,float),postRouteBookResidual=np.asarray(res,float));archives.append(arch(label+f'-step{n}.npz',ar));series.append(r);print(label,n,'fall',fall,'E',ev,'D',dep,'tag',tag.sum(),'L',L.sum(),'gross',gross,flush=True)
 B1=base.book(q,s,x['z'],m,T,I,L,x['C'],fp,OMEGA,e,jg);bankres=bank.astype(np.longdouble).sum()+B1[1]+np.longdouble(inactive)-orig.astype(np.longdouble).sum()
 if abs(bankres)>0.25:raise ArithmeticError('closing one bank')
 # Uniform-depth storage thresholds are diagnostics, not assumed storage/river
 # capacities. Actual face model always routes available liquid, closed crop.
 thresholds=[1e-6,1e-4,1e-3]
 return dict(label=label,case=case,site=site,config=dict(active=active,warm=warm,contact=contact,settle=settle,route_on=route_on,dt=dt,steps=steps),sourceSHA=x['sourceSHA'],geometrySHA=x['geometrySHA'],parent=j,areaM2=float(a.sum()),backgroundFraction=x['bg'],actualOpeningShareKg=float(x['openingShare'].sum()),inactiveKg=inactive,openingFineWaterKg=float(W0),openingFineT=x['openingSurfaceT'],openingDeepT=x['openingDeepT'],openingDeepTAfter=x['openingDeepTAfter'],warmingDeepDebitJ=x['warmingExistingDeepDebitJ'],openingResidual=x['openingResidual'].tolist(),openingBankResidualKg=x['bankResidual'],closingBankResidualKg=float(bankres),openingShareE=x['Q132SurfaceShareE'],openingShareJ=x['Q132SurfaceShareJ'],openingAirLowerIkg=float(atm.constituent(x['q'])[j,0,2]*A[j]),openingAreaFractionAirIceKg=float((atm.constituent(x['q'])[j,:,2]).sum()*a.sum()),openingAreaFractionAirWaterKg=float(x['q'][j,:,5].sum()*a.sum()),cumulativeActualIceKg=fall,cumulativeEvapKg=ev,cumulativeVapourDepKg=dep,cumulativeTagEvapKg=tagEvap,finalTagKg=float(tag.sum()),finalLiquidKg=float(L.sum()),finalIceKg=float(I.sum()),cumulativeGrossKg=gross,thresholdSensitivity=[dict(depthM=h,requiredKg=float(h*1000*a.sum()),actualFinalAreaFraction=float(a[L/(1000*a)>=h].sum()/a.sum()),allFallLiquidUpperFilmM=float(fall/(1000*a.sum())))for h in thresholds],accepted=len(series),failure=failure,archives=archives,series=series)

def main():
 rows=[]
 ev=evidence();(P/'evidence.json').write_text(json.dumps(ev,indent=2,allow_nan=False)+'\n')
 cfg=[dict(label='cold_actual'),dict(label='warm_actual',warm=True),dict(label='cold_sealed',contact=False),dict(label='warm_sealed',warm=True,contact=False),dict(label='warm_no_fall',warm=True,settle=False),dict(label='warm_mobile',warm=True,active=True),dict(label='pericold_heldout',case='pericold',warm=True,dt=75.,steps=6),dict(label='valles_heldout',site='valles',warm=True,dt=75.,steps=6)]
 for c in cfg:
  rows.append(run(**c));(P/'results.json').write_text(json.dumps(dict(modelSHA=sha(P/'model.py'),cases=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
