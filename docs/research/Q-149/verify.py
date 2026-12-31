"""Independent audit of actual sources and whole repeated-state lineage.
Does not call Q149 opening, step, or Q140 route."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,math
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
sys.path.insert(0,str(D/'Q-134'));q134=load('q149v_q134','Q-134/model.py');sys.path.pop(0)
q122=q134.q122;q116=q122.q116;base=q134.base;q114=q134.q114;atm=q134.atm;q80=q122.q86.q80;G=q134.G;CS=q134.CS;CD=q134.CD;omega=q134.OMEGA
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
cnt=0
def check(c):
 global cnt
 cnt+=np.size(c);assert np.all(c)
def near(a,b,rtol=0.,atol=0.):
 a,b=np.asarray(a),np.asarray(b);check(np.abs(a-b)<=atol+rtol*np.abs(b))
def arload(meta):
 f=P/meta['file'];check(f.stat().st_size==meta['bytes']);check(f.stat().st_size<800000);check(sha(f)==meta['sha256']);return np.load(f,allow_pickle=False)
evidence=json.load(open(P/'evidence.json'))
for e in evidence['q132']:
 a=np.load(D/'Q-132'/e['file']);check(sha(D/'Q-132'/e['file'])==e['SHA']);j=e['parent'];A=e['areaM2'];near(e['cumulativeIceColumnKgM2'],a['I_ice_settled'][j]);near(e['cumulativeUniformIceKg'],a['I_ice_settled'][j]*A);near(e['cumulativeUniformVapourEvapKg'],a['I_evaporated'][j]*A);near(e['cumulativeUniformVapourDepKg'],a['I_deposited'][j]*A)
 near(e['openingAirCol'],a['initial_q'][j,:,5]);near(e['closingAirCol'],a['final_q'][j,:,5]);near(e['closingSuspendedIceCol'],a['final_q'][j,:,5]-a['final_q'][j,:,6]-a['final_q'][j,:,7])
 if j==83:check(e['cumulativeUniformIceKg']==0.)
 prev=-1.;ss=0.
 for s in e['sampled']:
  aa=np.load(D/'Q-132'/s['file']);check(sha(D/'Q-132'/s['file'])==s['SHA']);check(s['time']>prev);prev=s['time'];near(s['values'],aa['ice_settled'][[83,228]]);near(s['evap'],aa['evaporated'][[83,228]]);near(s['dep'],aa['deposited'][[83,228]]);ss+=s['values'][0 if j==83 else 1]
 check(ss<=e['cumulativeIceColumnKgM2']+1e-14)
for e in evidence['q138sampled']:
 a=np.load(D/'Q-138'/e['file']);check(sha(D/'Q-138'/e['file'])==e['SHA']);near(e['vallesHellasIceColumn'],a['ice_settled'][[83,228]]);near(e['vallesHellasVapourEvapColumn'],a['evaporated'][[83,228]])
for e in evidence['q138summaries']:
 a=np.load(D/'Q-138'/e['file']);check(sha(D/'Q-138'/e['file'])==e['SHA']);idx=[83,228];check(e['grossNotRecoverable']);near(e['openingWaterCols'],a['q0'][idx,:,5]);near(e['finalWaterCols'],a['q'][idx,:,5]);near(e['finalIceCols'],a['q'][idx,:,5]-a['q'][idx,:,6]-a['q'][idx,:,7]);near(e['netGroundColumn'],a['s'][idx,0]-a['s0'][idx,0])
data=json.load(open(P/'results.json'));check(sha(P/'model.py')==data['modelSHA']);metrics={};cases={r['label']:r for r in data['cases']}
for row in cases.values():
 cfg=row['config'];site=row['site'];j=row['parent'];fp=q116.footprint(site,shift=(2,-2)if site=='hellas'else(0,0));m=fp['m'];A=m.area;a=fp['A'];z=fp['z'];dt=cfg['dt'];ar=arload(row['archives'][0])
 oldf=D/'Q-132'/f"{row['case']}-cumulative.npz";old=np.load(oldf);check(sha(oldf)==row['sourceSHA']);localf=D/'Q-116'/('hellas_heldout.npz'if site=='hellas'else'valles_fine.npz');local=np.load(localf);check(sha(localf)==row['geometrySHA'])
 check(ar['A']==local['A']);check(ar['z']==local['z']);check(ar['parentZ']==old['z']);check(ar['parentArea']==A);check(ar['parentXYZ']==m.xyz);check(ar['parentArea']==old['area']);check(ar['q0']==old['final_q']);check(ar['C']==CS*a)
 bank0=local['parentGroundBankInitial'];sel=old['bank']*A;check(ar['bank0']==bank0);check(ar['selected']==sel);check(ar['bank']==bank0-sel);check(ar['bank']>=0)
 bg=1-a.sum()/A[j];near(row['backgroundFraction'],bg);s=old['final_s'].copy();s[j]*=bg;check(s==ar['s0'])
 share=old['final_s'][j,0]*a;check(share==ar['openingShare']);near(ar['I0']+ar['L0']+ar['inactiveI']+ar['inactiveL'],share,atol=1e-8)
 ts,td,l=q114.ground.surface_decode(old['final_s'][j:j+1],q114.p,CS,CD);near(row['openingFineT'],ts[0]);near(row['openingDeepT'],td[0])
 if not cfg['active']:check(ar['I0']+ar['L0']==0.);near(ar['inactiveI']+ar['inactiveL'],share,atol=1e-8)
 else:check(ar['inactiveI']+ar['inactiveL']==0.)
 origT=np.full_like(a,ts[0]);origI=(old['final_s'][j,0]-l[0])*a if cfg['active'] else np.zeros_like(a);origL=l[0]*a if cfg['active']else np.zeros_like(a)
 dE=np.sum((q122.solidH(ar['T0'],ar['I0'],ar['L0'],ar['C'],a)-q122.solidH(origT,origI,origL,ar['C'],a)).astype(np.longdouble))
 near(row['warmingDeepDebitJ'],dE,atol=.2);near(row['openingDeepTAfter'],td[0]-dE/(CD*a.sum()),atol=2e-12);check(row['openingDeepTAfter']>=155.)
 q,s,T,I,L=[ar[k].copy()for k in('q0','s0','T0','I0','L0')];C=ar['C'];parentZ=ar['parentZ'];e,jg=ar['openingExtra'];tag=np.zeros_like(T);inactive=row['inactiveKg'];bank=ar['bank']
 B0=base.book(q,s,parentZ,m,T,I,L,C,fp,omega,e,jg);origbook=np.sum(A[:,None].astype(np.longdouble)*old['final_book'].astype(np.longdouble),axis=0,dtype=np.longdouble)
 check(np.abs((B0+np.array([0,inactive,0,0]))-origbook)/np.maximum(1.,abs(origbook))<2e-12)
 near(B0[1]+inactive+bank.astype(np.longdouble).sum(),bank0.astype(np.longdouble).sum(),atol=.25)
 mass0=(I+L).sum(dtype=np.longdouble);fall=ev=dep=tagEv=gross=0.;terrain=np.longdouble(0.);maxrel=0.;direct=0
 for n,r in enumerate(row['series']):
  a0=arload(row['archives'][n+1])
  qprojected,_=q134.gc.atm.geometry(q,parentZ);check(a0['contact_parent_q0']==qprojected);check(a0['s0']==s);check(a0['contact_groundT0']==T);check(a0['contact_groundI0']==I);check(a0['contact_groundL0']==L);check(a0['tagOpening']==tag)
  # Exact actual Q134 contact parcel finite balance and donor retained ice.
  dm=a0['contact_V']-a0['contact_v0'];near(dm,a0['contact_dm'],atol=1e-15);near(I+L-a0['IContact']-a0['LContact'],dm,atol=1e-8)
  near(a0['contact_pressureFinal'],a0['contact_parent_Pb0'][j],atol=1e-8)
  if not cfg['contact']:check(dm==0.)
  near((a0['contact_parent_q1'][j,0,5]-q[j,0,5])*A[j],dm.sum(),atol=.02)
  # The exact Q45 single ice debit, no double credit. Original source/numeric
  # rate recovered from actual q_fall and Q107; verify actual native Q45.
  depI=a0['fine_fineDepositKg'];bgIce=a0['ground_ice_settled'][j]*A[j];gmeta=r['ground'];near(depI.sum()+bgIce,gmeta['fullParentIceDebitKg'],atol=1e-8)
  if gmeta['simultaneous']:
   qf,aGeom=atm.geometry(a0['q_fall'],parentZ);active=atm.constituent(qf)[:,0,2]>0
   rate,*_=q114.drag_rate(aGeom,0,3e-6,active);p=q114.col.q55.layer_params(qf[j],q114.p)[0];mj=base.subset(m,[j])
   rq,rs,ff=q114.ground.exchange(qf[j,:1],s[j:j+1],mj,p,dt,CS*bg,CD*bg,0.,rate[j])
   check(rq==a0['fine_parentRawSettledQ']);check(rs==a0['fine_parentRawSettledSurface'])
   near(depI,ff['ice_settled'][0]*a,atol=1e-12);near(a0['fine_fineDonorHplusKEJ'],ff['condensate_energy'][0]*a,atol=1e-9)
   near(a0['fine_fineDatumJ'],G*(parentZ[j]-z)*depI,atol=1e-9);near(a0['fine_fineRelativeMomentum'],a[...,None]*(qf[j,0,1:4]-rq[0,1:4]),atol=1e-8);direct+=1
  else:check(depI==0.)
  near(a0['I1']+a0['L1']-a0['IContact']-a0['LContact'],depI,atol=1e-8)
  if not cfg['settle']:check(depI==0.)
  tr=np.maximum(dm,0.)*np.divide(tag,I+L,out=np.zeros_like(tag),where=I+L>0);near(tr,a0['tagEvaporated'],atol=1e-10);near(tag-tr+depI,a0['tagBeforeRoute'],atol=1e-10)
  # Actual zero-source unsplit Q80 receiving solver replay, same native face
  # grid, no donor energy, no hidden sink.
  src=q80.q74.Ice(0,float(fp['g'].z[0]),float(a.flat[0]),0.,1.,270.,1.)
  if cfg['route_on']:
   rr=q80.ThermalRouting(fp['g'],src,a0['T1'],C,initial_ice=a0['I1'],initial_liquid=a0['L1']).simulate([],0.,duration_s=dt,thermal_dt_s=dt,route_dt_s=dt,enabled=False,record=1)
   near(rr['temperature'],a0['postRouteT'],atol=2e-10);near(rr['liquid'],a0['postRouteL'],atol=1e-8);near(rr['ice'],a0['postRouteI'],atol=1e-8)
   near(rr['rows'][-1]['gross_face_water_kg'],r['route']['grossKg'],atol=1e-8);check(rr['rows'][-1]['source_debit_kg']==0.);check(rr['rows'][-1]['heat_delivered_J']==0.)
  else:check(a0['postRouteT']==a0['T1']);check(a0['postRouteL']==a0['L1']);check(a0['postRouteI']==a0['I1'])
  q,s,T,I,L,tag=[a0[k]for k in('q_final','s1','postRouteT','postRouteI','postRouteL','tagFinal')]
  check(tag>=-1e-9);check(tag<=I+L+1e-8);near(tag.sum(),a0['tagBeforeRoute'].sum(),atol=1e-8)
  e+=r['contact']['relativeKEtoGroundJ']+r['route']['faceDissJ'];jg+=r['contact']['angularGroundRelative']+gmeta['fineRemapJ']+r['route']['groundAngularRemap'];near([e,jg],a0['postRouteExtra'],rtol=4e-15,atol=1e-5)
  fall+=float(depI.sum());ev+=float(np.maximum(dm,0.).sum());dep+=float(-np.minimum(dm,0.).sum());tagEv+=float(tr.sum());gross+=r['route']['grossKg'];terrain+=np.longdouble(a0['terrain'][0])
  B=base.book(q,s,parentZ,m,T,I,L,C,fp,omega,e,jg);res=B-B0;res[3]-=terrain;rel=abs(res)/np.maximum(1.,abs(B0));maxrel=max(maxrel,float(rel.max()))
  check(rel<2e-11);near(B,a0['postRouteBook'],rtol=3e-15,atol=1.)
  near(B[1]+inactive+bank.astype(np.longdouble).sum(),bank0.astype(np.longdouble).sum(),atol=.25)
  near((I+L).sum(dtype=np.longdouble)-mass0,fall-ev+dep,atol=1e-6);near(tag.sum()+tagEv,fall,atol=1e-6)
  near([fall,ev,dep,tagEv,gross],[r[k]for k in ('cumulativeIceKg','cumulativeEvapKg','cumulativeVapourDepKg','cumulativeTagEvapKg','cumulativeGrossKg')],atol=1e-7)
 near([fall,ev,dep,tagEv,tag.sum(),L.sum(),I.sum(),gross],[row[k]for k in ('cumulativeActualIceKg','cumulativeEvapKg','cumulativeVapourDepKg','cumulativeTagEvapKg','finalTagKg','finalLiquidKg','finalIceKg','cumulativeGrossKg')],atol=1e-7)
 check(row['accepted']==len(row['series']));check(row['accepted']+1==len(row['archives']))
 for t in row['thresholdSensitivity']:
  h=t['depthM'];near(t['requiredKg'],h*1000*a.sum(),atol=1e-8);near(t['actualFinalAreaFraction'],a[L/(1000*a)>=h].sum()/a.sum(),atol=1e-12)
 metrics[row['label']]=dict(maxRelative=maxrel,actualSingleDebitReplay=direct,fallKg=fall,evapKg=ev,finalTagKg=float(tag.sum()),grossKg=gross)
check(cases['warm_actual']['cumulativeActualIceKg']>0.);check(cases['warm_actual']['cumulativeEvapKg']>0.);check(cases['cold_actual']['finalLiquidKg']==0.);check(cases['warm_actual']['finalLiquidKg']>0.);check(cases['warm_sealed']['finalLiquidKg']>cases['warm_actual']['finalLiquidKg']);check(cases['warm_no_fall']['finalLiquidKg']==0.);check(cases['warm_mobile']['openingFineWaterKg']>0.)
(P/'verification.json').write_text(json.dumps(dict(passed=True,checks=cnt,metrics=metrics),indent=2,allow_nan=False)+'\n');print('PASS',cnt)
