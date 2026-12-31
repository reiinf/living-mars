"""Matched donor/receiver partitions, repeated real contact/H+vertical states."""
from model import *
import zipfile,io

def arch(name,arrays):
 path=P/name
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as zz:
  for k,v in sorted(arrays.items()):
   b=io.BytesIO();np.save(b,np.asarray(v),allow_pickle=False);zi=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));zi.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(zi,b.getvalue())
 with np.load(path,allow_pickle=False)as zz:assert all(zz[k].tobytes()==np.asarray(v).tobytes()for k,v in arrays.items())
 if path.stat().st_size>799999:raise ValueError(('archive limit',name,path.stat().st_size))
 return dict(name=name,bytes=path.stat().st_size,sha256=sha(path))

def run(label,case='valles_cold',mixed_lower=True,lowerT=180.,seed_fraction=.006,Tg=190.,bulkT=175.,wind_ms=3.7,upper_fraction=.003,bulk_fraction=.0015,upperT=188.,K=432.1,k=1.7e-8,r=2.7e-6,dt=17.,steps=3,omega=-5.7e-5,contact_on=True,access=True,fall=True,settle=True,fine_settle=True):
 x=initialize(case,mixed_lower,lowerT,seed_fraction=seed_fraction,Tg=Tg,bulkT=bulkT,wind_ms=wind_ms,upper_fraction=upper_fraction,bulk_fraction=bulk_fraction,upperT=upperT)
 q,s,T,I,L=[x[key].copy()for key in('q','s','T','I','L')];m=x['m'];j=x['fp']['parent'];A=m.area
 B0=base.book(q,s,x['z'],m,T,I,L,x['C'],x['fp'],omega);initial=x['bank'].astype(np.longdouble).sum()+B0[1]+np.longdouble(x['inactive']);original=x['bank0'].astype(np.longdouble).sum();e=jg=0.;series=[];archives=[];terrain=0.
 for n in range(steps):
  q,s,T,I,L,e,jg,out,ar=step(q,s,T,I,L,x,dt,contact_on,access,K,k,r,omega,e,jg,fall,settle,fine_settle);series.append(out);terrain+=out['terrainTorque'];ar['bank']=x['bank'];ar['bank0']=x['bank0'];ar['backgroundFraction']=x['bg'];archives.append(arch(label+f'-step{n}.npz',ar));print(label,n,'contact',out['contact']['netVaporKg'],'total settle',out['ground']['fullParentIceDebitKg'],'fine settle',out['ground']['fineActualIceKg'],'fine water',out['fineWaterKg'],'rel',out['wholeRelative'],flush=True)
 B1=base.book(q,s,x['z'],m,T,I,L,x['C'],x['fp'],omega,e,jg);final=x['bank'].astype(np.longdouble).sum()+B1[1]+np.longdouble(x['inactive']);diff=B1-B0;diff[3]-=np.longdouble(terrain)
 if abs(final-original)>.1 or abs(initial-original)>.1 or abs(final-initial)>.01:raise ArithmeticError('single GRS bank')
 return dict(label=label,case=case,config=dict(mixed_lower=mixed_lower,lowerT=lowerT,seed_fraction=seed_fraction,Tg=Tg,bulkT=bulkT,wind_ms=wind_ms,upper_fraction=upper_fraction,bulk_fraction=bulk_fraction,upperT=upperT,K=K,k=k,r=r,dt=dt,steps=steps,omega=omega,contact_on=contact_on,access=access,fall=fall,settle=settle,fine_settle=fine_settle),sourceSHA=x['sourceSHA'],parent=j,backgroundFraction=x['bg'],openingUpperKg=x['openingUpperKg'],openingBulkKg=x['openingBulkKg'],openingVaporSeedKg=x['initialVaporSeedKg'],openingLowerCloudKg=x['openingLowerCloudKg'],openingLowerEnergyDeltaJ=x['openingLowerEnergyDeltaJ'],openingUpperEnergyDeltaJ=x['openingUpperEnergyDeltaJ'],openingWindEnergyDeltaJ=x['openingWindEnergyDeltaJ'],openingConditionalGroundEnergyDeltaJ=x['conditioningGroundDeltaJ'],inactiveFinePoreSourceKg=x['inactive'],openingBankResidualKg=float(initial-original),closingBankResidualKg=float(final-original),bankChangeKg=float(final-initial),openingBook=np.asarray(B0,float).tolist(),closingBook=np.asarray(B1,float).tolist(),totalResidual=np.asarray(diff,float).tolist(),cumulativeFineRelativeJ=jg,cumulativeRegionalContactDissipationJ=e,finalFineIceKg=float(I.sum()),finalFineLiquidKg=float(L.sum()),series=series,archives=archives)

def main():
 configs=[dict(label='mixed_strong'),dict(label='mixed_bgonly',fine_settle=False),dict(label='mixed_closed',contact_on=False,access=False),dict(label='mixed_closed_bgonly',contact_on=False,access=False,fine_settle=False),dict(label='mixed_no_settle',settle=False),dict(label='warm_mixed',case='valles_fine',Tg=None,bulkT=280.,seed_fraction=.006),dict(label='heldout',lowerT=182.,r=4.2e-6,K=590.,k=2.1e-8,omega=4.2e-5,dt=29.,steps=2,wind_ms=-4.1)]
 # Exact Q128 existing closed controls, no new lower conditioning.
 for prefix in ('warm','cold'):
  old=next(c for c in json.load(open(D/'Q-128/results.json'))['cases']if c['label']==prefix+'_closed');cfg=old['config'].copy();cfg.update(label='q128_'+prefix+'_closed',case=old['case'],mixed_lower=False,contact_on=False,access=True);configs.append(cfg)
 rows=[]
 for c in configs:
  rows.append(run(**c));(P/'partial.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
 deps=['Q-128/model.py','Q-128/results.json','Q-122/model.py','Q-114/model.py','Q-108/model.py','Q-86/model.py','Q-80/model.py','Q-45/warm-column/model.py','Q-107/model.py','Q-116/model.py','Q-110/model.py','Q-84/experiment.py'];data=dict(scope='Actual Q122/Q108/Q114 parent with mixed gas-only escrow and simultaneous fine+background ice debit, one conditional GRS bank, no radiation/IX',inputs={p:sha(D/p)for p in deps},modelSha=sha(P/'model.py'),gasContactSha=sha(P/'gas_contact.py'),cases=rows)
 (P/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');(P/'partial.json').unlink(missing_ok=True)
if __name__=='__main__':main()
