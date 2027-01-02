"""First actual negative macro pressure step and adjacent exact uncached controls.
This is finite model route attribution, not proof of a real pressure turnover
or an independently perturbed causal thermal experiment."""
from audit import P,q,W,G,ext,SCALARS,iv
from retention import read,sha
from settling import col,M117
import numpy as np,json,math
def run():
 d=json.loads((P/'continue-index.json').read_text());tr=json.loads((P/'trend.json').read_text())
 first=tr['pressureExtrema'].get('firstNonpositive')
 assert first is not None and first['deltaPa']<0
 sol,i=first['sol'],first['localStep'];c=d['chunks'][sol-1];s,r,rt=read(P,c)
 with np.load(P/c['file'],allow_pickle=False) as a:stats=a[c.get('entryPrefix','')+'stats']
 assert 0<i<len(r)-1
 rows=[];raw={};checks=0
 for j in (i-1,i,i+1):
  invokes=[];num=[0];oldSurface=M117.surface
  def observed(A,U,M,C,*args,**kw):
   ans=oldSurface(A,U,M,C,*args,**kw);k=num[0];num[0]+=1
   band=k%q.N;half=k//q.N;B,V,Z,info=ans
   a,T,S,_=col(A,U,M,C);b,T2,S2,_=col(B,V,Z,C)
   pc=float(a['P']*A[0,0]/a['n'][0]);pc2=float(b['P']*B[0,0]/b['n'][0])
   dm=float(info['dm']);before=float(M);after=float(Z)
   # q117 direct surface exchange keeps total species+ground carbon
   # and total finite energy; settling is an earlier separate operator.
   masserr=float((B[:,0]+B[:,2]).sum()+Z-(A[:,0]+A[:,2]).sum()-M)
   energyerr=float(b['E'].sum()+V-a['E'].sum()-U)
   assert abs(after-before-dm)<1e-9 and abs(masserr)<1e-9 and abs(energyerr)<2e-6
   affinity=float(math.log(pc)-M117.log_sat(T)) if pc>0 and 85<=T<=200 else None
   afterAffinity=float(math.log(pc2)-M117.log_sat(T2)) if pc2>0 and 85<=T2<=200 else None
   invokes.append(dict(latitude=float(q.lat[band]),band=band,half=half,dmKgM2=dm,groundBefore=before,groundAfter=after,groundTbeforeK=float(T),groundTafterK=float(T2),pCO2beforePa=pc,pCO2afterPa=pc2,logSaturationRatioBefore=affinity,logSaturationRatioAfter=afterAffinity,mode=info['mode'],massResidualKgM2=masserr,energyResidualJm2=energyerr,entropyChange=float(S2-S)))
   return ans
  try:
   M117.surface=observed
   B,V,Z,st,stg,keys,*_=ext.step(*q.unpack(s[j]),float(r[j,1]),q.SOL[int(r[j,2])],strict=True,conditional=True,extend=True)
  finally:M117.surface=oldSurface
  assert num[0]==2*q.N
  assert np.array_equal(q.pack(B,V,Z),s[j+1]) and np.array_equal(np.array([st[k] for k in SCALARS]+st['contacts']),stats[j]);checks+=3
  ar=np.array([v['dmKgM2']for v in invokes]).reshape(2,q.N)
  assert np.array_equal(ar,rt[j,:,:,2]);checks+=ar.size
  assert np.all(rt[j,:,:,1]==0);checks+=ar.size
  dP=float(G*W@(s[j+1,:,[0,1,2,4,5,6]].sum(0)-s[j,:,[0,1,2,4,5,6]].sum(0)))
  pbefore=float(G*(W@s[j,:, [0,1,2,4,5,6]].sum(0)));pafter=float(G*(W@s[j+1,:, [0,1,2,4,5,6]].sum(0)))
  pByBand=(-G*ar.sum(0)*W)
  assert abs(pByBand.sum()-dP)<1e-9 and abs(pafter-pbefore-dP)<1e-9;checks+=2
  rows.append(dict(sol=sol,localStep=j,globalStartingStep=int(r[j,4]),elapsedStart=float(r[j,0]),h=float(r[j,1]),forcingIndex=int(r[j,2]),forcingEndLs=float(q.END[int(r[j,2])]),PbeforePa=pbefore,PafterPa=pafter,deltaPPa=dP,pressureByBandPa=pByBand.tolist(),exactUncachedEndpointStats=True,exactDirectOperatorReturnAmounts=True,surface=invokes))
  key=f'step{j:02}';raw[key+'_states']=s[j:j+2];raw[key+'_record']=r[j];raw[key+'_stages']=stg
 assert rows[0]['deltaPPa']>0 and rows[1]['deltaPPa']<0 and rows[2]['deltaPPa']>0
 # Exact previous contact operator: prior-step P2→C3 at N85.
 kp=d['stageKeys'];st=raw[f'step{i-1:02}_stages'];va=st[kp.index('P2')];vb=st[kp.index('C3')]
 za=iv.independent(va,True);zb=iv.independent(vb,True);band=int(np.flatnonzero(q.lat==85)[0]);da=zb['A'][band]-za['A'][band]
 assert np.max(abs(da.sum(0)[:3]))<1e-10 and abs(da.sum(0)[3])<2e-6
 assert np.array_equal(va[band,8:],vb[band,8:]) and abs(za['Ps'][band]-zb['Ps'][band])<1e-10
 assert np.max(abs(zb['book']-za['book']))<2e-6;checks+=8
 trigger=dict(sol=sol,localStep=i-1,stageFrom='P2',stageTo='C3',latitude=85.,densityContrastBefore=float(za['D'][band]),densityContrastAfter=float(zb['D'][band]),lowerUpperCO2InertIceEnthalpyChanges=da.tolist(),groundStateBefore=va[band,8:].tolist(),groundStateAfter=vb[band,8:].tolist(),surfacePbeforePa=float(za['Ps'][band]),surfacePafterPa=float(zb['Ps'][band]),pCO2beforePa=float(za['pc'][band,0]),pCO2afterPa=float(zb['pc'][band,0]),groundTemperatureUnchangedK=float(za['Tg'][band]),globalBookDelta=(zb['book']-za['book']).tolist())
 out=dict(scope="three actually accepted adjacent steps; forcingEndLs is the forcing calendar index's endpoint, not resolved instantaneous orbital longitude; no sustained turnover inference",sourceIndexSha=sha(P/'continue-index.json'),checks=checks+3,rows=rows,precedingContactTrigger=trigger)
 (P/'pressure-dip.json').write_text(json.dumps(out,indent=2,allow_nan=False))
 # The archived trend-replay and settling-replay already contain the dip
 # stage. Keep adjacent distinct raw fixtures only, no duplicate dip fixture.
 raw={k:v for k,v in raw.items() if not k.startswith(f'step{i:02}_')}
 np.savez_compressed(P/'pressure-neighbors.npz',**raw)
 print('dip',out['checks'],[(x['localStep'],x['deltaPPa'],x['forcingEndLs'])for x in rows])
if __name__=='__main__':run()
