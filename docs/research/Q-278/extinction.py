"""Track suspended CO2 extinction on accepted states; distinguish finite thresholds and numerical zero."""
from audit import P,q,ext,SCALARS
import json,numpy as np
j=json.loads((P/'continue-index.json').read_text());old=j['initial']['cloudGlobalKg'];rows=[];crossings={};max_error=0.;last=None;checks=0
for c in j['chunks']:
 f=c.get('entryPrefix','')
 with np.load(P/c['file'],allow_pickle=False) as a:
  ss=a[f+'states'];rr=a[f+'records'];st=a[f+'stats']
 if last is not None:assert np.array_equal(ss[0],last);checks+=1
 last=ss[-1].copy();cloud=ss[:,:,[2,6]];assert np.all(cloud>=0);checks+=len(ss)
 total=cloud.sum(2)@q.W*q.AREA
 for i,r in enumerate(rr):
  row=dict(sol=c['sol'],localStep=i,globalStep=int(r[4])+1,t=float(r[0]+r[1]),Ls=float(q.END[int(r[2])]),kgBefore=float(total[i]),kgAfter=float(total[i+1]),positiveElementsBefore=int(np.count_nonzero(cloud[i])),positiveElementsAfter=int(np.count_nonzero(cloud[i+1])),smallestPositiveBefore=float(cloud[i][cloud[i]>0].min()) if np.any(cloud[i]>0) else None)
  for threshold in (1e6,1,1e-12,0):
   # For exact zero, require no positive local stock, not only a product that underflows.
   hit=total[i+1]<=threshold if threshold else not np.any(cloud[i+1]>0)
   if hit and str(threshold) not in crossings:
    A,U,M=q.unpack(ss[i]);B,V,Z,stats,*_=ext.step(A,U,M,float(r[1]),q.SOL[int(r[2])],strict=True,conditional=True,extend=True)
    assert np.array_equal(q.pack(B,V,Z),ss[i+1]);assert np.array_equal(np.array([stats[k]for k in SCALARS]+stats['contacts']),st[i]);checks+=2
    crossings[str(threshold)]={**row,'exactUncachedReplay':True}
 zero=np.flatnonzero(~np.any(cloud>0,axis=(1,2)));rows.append(dict(sol=c['sol'],cloudStartKg=float(total[0]),cloudEndKg=float(total[-1]),cloudMaxKg=float(total.max()),zeroEndpoints=int(len(zero)),positiveEndpointCount=len(total)-int(len(zero))))
 err=abs(total[-1]-c['metrics']['cloudGlobalKg']);max_error=max(max_error,float(err));assert err<=1e-10*max(1,total[-1]);checks+=1
out=dict(scope='Suspended CO2 accepted endpoints only, not water. Tiny positive concentrations depend on numerical precision; exact zero is an engine event, not empirical physical extinction or continuous microscale inference.',initialKg=old,finalKg=rows[-1]['cloudEndKg'],thresholdFirstCrossing=crossings,perSol=rows,maximumReportDisagreementKg=max_error,checks=checks)
(P/'cloud-extinction.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
