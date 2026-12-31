"""Matched regional contact frequencies plus actual Q114 transport."""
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

def run(label,case='valles_fine',mode='strong',seed_fraction=0.,Tg=None,wind_ms=None,upper_fraction=.005,bulk_fraction=.002,upperT=185.,bulkT=None,K=1000.,k=3e-8,r=3e-6,dt=30.,steps=3,omega=OMEGA,fall=True,settle=True):
 x=initialize(case,seed_fraction,Tg,wind_ms,upper_fraction,bulk_fraction,upperT,bulkT);q,s,T,I,L=[x[key].copy()for key in('q','s','T','I','L')];m=x['m'];j=x['fp']['parent'];A=m.area
 openingBook=book(q,s,x['z'],m,T,I,L,x['C'],x['fp'],omega);initial=x['bank'].astype(np.longdouble).sum()+openingBook[1]+np.longdouble(x['inactive']);original=x['bank0'].astype(np.longdouble).sum();e=jg=0.;series=[];archives=[];terrain=0.
 # Same initial case and coefficients; only contact cadence/availability differs.
 for n in range(steps):
  on=mode in ('strong','sealed') or mode=='weak' and n==0
  access=mode!='sealed'
  if mode not in ('strong','sealed','weak','closed'):raise ValueError('mode')
  q,s,T,I,L,e,jg,out,ar=step(q,s,T,I,L,x,dt,on,access,K,k,r,omega,e,jg,fall,settle);series.append(out);terrain+=out['terrainTorque'];ar['bank']=x['bank'];ar['bank0']=x['bank0'];ar['fineArea']=x['fineArea'];ar['backgroundFraction']=x['bg'];archives.append(arch(label+f'-step{n}.npz',ar));print(label,n,'contact',out['contact']['netVaporKg'],'bulk',out['parentGroundEvapKg'],out['parentGroundDepKg'],'fall',out['parentFallKg'],'relative',out['wholeRelative'],flush=True)
 closingBook=book(q,s,x['z'],m,T,I,L,x['C'],x['fp'],omega,e,jg);final=x['bank'].astype(np.longdouble).sum()+closingBook[1]+np.longdouble(x['inactive']);diff=closingBook-openingBook;diff[3]-=np.longdouble(terrain);ifine=float((I+L).sum(dtype=np.longdouble));surface=float(A@s[:,0]);air=float(A@q[:,:,5].sum(axis=1));
 if abs(final-original)>.1 or abs(initial-original)>.1 or abs(final-initial)>.01:raise ArithmeticError('single GRS bank')
 return dict(label=label,case=case,mode=mode,config=dict(seed_fraction=seed_fraction,Tg=Tg,wind_ms=wind_ms,upper_fraction=upper_fraction,bulk_fraction=bulk_fraction,upperT=upperT,bulkT=bulkT,K=K,k=k,r=r,dt=dt,steps=steps,omega=omega,fall=fall,settle=settle),sourceSHA=x['sourceSHA'],parent=j,backgroundFraction=x['bg'],fineArea=x['fineArea'],openingUpperKg=x['openingUpperKg'],openingBulkKg=x['openingBulkKg'],openingVaporSeedKg=x['initialVaporSeedKg'],openingConditionalGroundEnergyDeltaJ=x['conditioningGroundDeltaJ'],openingWindEnergyDeltaJ=x['openingWindEnergyDeltaJ'],openingVaporSeedH_J=x['initialVaporSeedH_J'],openingUpperEnergyDeltaJ=x['openingUpperEnergyDeltaJ'],openingBulkGroundEnergyJ=x['openingBulkGroundEnergyJ'],openingBulkT=x['openingBulkT'],inactiveFinePoreSourceKg=x['inactive'],openingBankResidualKg=float(initial-original),closingBankResidualKg=float(final-original),bankChangeKg=float(final-initial),openingBook=np.asarray(openingBook,float).tolist(),closingBook=np.asarray(closingBook,float).tolist(),totalResidual=np.asarray(diff,float).tolist(),finalFineWaterKg=ifine,finalSurfaceWaterKg=surface,finalAirWaterKg=air,cumulativeGroundRelativeKE_J=e,cumulativeFineAngularJ=jg,series=series,archives=archives)

def main():
 configs=[]
 for mode in ('strong','weak','closed','sealed'):
  configs.append(dict(label='warm_'+mode,mode=mode))
 for mode in ('strong','weak','closed','sealed'):
  configs.append(dict(label='cold_'+mode,case='valles_cold',seed_fraction=.01,Tg=200.,bulkT=180.,mode=mode))
 configs+= [dict(label='dry',case='valles_zero',upper_fraction=0.,bulk_fraction=0.,K=0.,k=0.,fall=False,settle=False,mode='closed',steps=2),dict(label='heldout',case='valles_cold',seed_fraction=.006,Tg=190.,bulkT=175.,wind_ms=3.7,upper_fraction=.003,bulk_fraction=.0015,upperT=188.,K=432.1,k=1.7e-8,r=2.7e-6,dt=17.,steps=2,omega=-5.7e-5)]
 rows=[]
 for c in configs:
  rows.append(run(**c))
  (P/'partial.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
 deps=['Q-122/model.py','Q-122/README.md','Q-122/results.json','Q-114/model.py','Q-108/model.py','Q-86/model.py','Q-45/warm-column/model.py','Q-107/model.py','Q-116/model.py','Q-110/model.py','Q-84/experiment.py'];data=dict(scope='Actual Q122 regional contact/H + Q114 vertical/mix/fall/ground, disjoint ground area, fixed conditional GRS lineage, no radiation or IX',inputs={p:sha(D/p)for p in deps},modelSha=sha(P/'model.py'),cases=rows)
 (P/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');(P/'partial.json').unlink(missing_ok=True)
if __name__=='__main__':main()
