"""Run each finite case, save deterministic compact step packs and provenance."""
from model import *
import zipfile,io

def arch(name,arrays):
 path=P/name
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as zz:
  for k,v in sorted(arrays.items()):
   b=io.BytesIO();np.save(b,np.asarray(v),allow_pickle=False);zi=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));zi.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(zi,b.getvalue())
 with np.load(path,allow_pickle=False)as zz:assert all(zz[k].tobytes()==np.asarray(v).tobytes()for k,v in arrays.items())
 if path.stat().st_size>799999:raise ValueError('archive limit')
 return dict(name=name,bytes=path.stat().st_size,sha256=sha(path))

def run(label,case,group=1,seed_fraction=0.,Tg=None,contact_on=True,access=True,dt=30.,steps=3,omega=OMEGA,wind_ms=None):
 x=opening(case,group=group,seed_fraction=seed_fraction,Tg=Tg,wind_ms=wind_ms);q,T,I,L=[x[k].copy()for k in('q','T','I','L')];m=x['m'];j=x['fp']['parent'];A=m.area
 openingTracked=np.sum(A[:,None].astype(np.longdouble)*q[:,:,5],dtype=np.longdouble)+np.sum((I+L).astype(np.longdouble))+x['inactive'];
 openingResid=float(np.longdouble(x['bank'][j])+openingTracked-np.longdouble(x['bank0'][j]));series=[];out={};angularGround=0.;diss=0.
 for k in range(steps):
  q,T,I,L,r,a=step(q,x['z'],m,x['fp'],T,I,L,x['C'],dt=dt,contact_on=contact_on,access=access,omega=omega);series.append(r);out.update({f's{k}_{key}':v for key,v in a.items()});angularGround+=r['angularGroundRelative'];diss+=r['relativeKEtoGroundJ'];print(label,k,r['netVaporKg'],r['pistonWorkJ'],r['representedEnergyResidualJ'],flush=True)
 closingTracked=np.sum(A[:,None].astype(np.longdouble)*q[:,:,5],dtype=np.longdouble)+np.sum((I+L).astype(np.longdouble))+x['inactive'];closingResid=float(np.longdouble(x['bank'][j])+closingTracked-np.longdouble(x['bank0'][j]));assert abs(openingResid)<.001 and abs(closingResid)<.001
 out.update(bank=x['bank'],bank0=x['bank0'],openingParentQ=x['q'],openingGroundT=x['T'],openingGroundI=x['I'],openingGroundL=x['L'],closingParentQ=q,closingGroundT=T,closingGroundI=I,closingGroundL=L)
 archive=arch(label+'.npz',out)
 return dict(label=label,case=case,group=group,seed_fraction=seed_fraction,Tg=Tg,contact_on=contact_on,access=access,dt=dt,steps=steps,omega=omega,openingWindMs=wind_ms,openingWindEnergyDeltaJ=x['openingWindEnergyDeltaJ'],sourceSHA=x['sourceSHA'],openingVaporSeedKg=x['initialVaporSeedKg'],openingVaporSeedH_J=x['initialVaporSeedH_J'],openingConditioningGroundDeltaJ=x['conditioningGroundDeltaJ'],openingMassRoundingKg=x['openingMassRounding'],sourcePoreFixedKg=x['inactive'],fixedGroundEnergyJ=x['fixedGroundEnergy'],openingStockResidualKg=openingResid,closingStockResidualKg=closingResid,cumulativeAngularGroundRelative=angularGround,cumulativeDissipationJ=diss,series=series,archive=archive)

def main():
 configs=[('warm','valles_fine'),('warm_coarse','valles_coarse',2),('cold_conditioned','valles_cold',1,.01,200.),('cold_unseeded','valles_cold',1,0.,200.),('sealed','valles_fine',1,0.,None,True,False),('closed','valles_fine',1,0.,None,False,False),('dry','valles_zero',1,0.,None,True,True),('heldout_reverse_rotation','valles_cold',1,.006,190.,True,True,17.,2,-5.7e-5,3.7)]
 rows=[run(*c)for c in configs];deps=['Q-116/model.py','Q-116/results.json','Q-108/model.py','Q-84/experiment.py','Q-86/model.py','Q-110/model.py','Q-45/model.py'];data=dict(scope='Conditional finite contact equilibrium + actual Q108, no IX or physical contact rate',inputs={p:sha(D/p)for p in deps if (D/p).exists()},modelSha=sha(P/'model.py'),cases=rows)
 (P/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
