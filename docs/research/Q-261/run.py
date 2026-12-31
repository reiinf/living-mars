from model import *
import json,hashlib
from dataclasses import asdict,replace
SKEY=('T','P','c','xb','pvb','bulkV','bulkVapor','bulkIce','bulkDry','frost','U','S','totalWater','totalDry','filmWater','filmDry')
PKEY=('z','xs','residual','D12','DK','De','g0','xeq','guessT','guessP','guessC','guessXb')
FKEY=('dt','dS','iterations','vaporResidual','dryResidual')
def sx(s):return [float(s[x])for x in SKEY]
def sh(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def get(z,geo='axial'):
 e=z['policy'];return k.Policy(k.f.Sleeve(m.Tube(**e['sleeve']['tube']),e['sleeve']['fraction'],1.,False),geo,e['alphaCapture'],e['alphaRelease'],e['kn'],e['binary'])

def sim(name,sys,s,e,source,targets,h0,hmax,growth=1.35):
 start=s;t=0.;rows=[];states=[];nv=[];nd=[];x=[];pr=[];F=[];vf=[];df=[];check=[];retries=0;failure=None;dt=h0;idx=0;ice0=s['frost'];targets=sorted(targets)
 while idx<len(targets):
  target=targets[idx];hh=min(dt,target-t)
  if hh<5*max(p.L for p in sys.paths)/180.:
   # Avoid a final sub-acoustic sliver: previous step schedule lands at
   # exact target or combine with remaining supported interval.
   if target-t<1e-8:idx+=1;continue
   failure='target interval shorter than acoustic guard';break
  for n in range(24):
   try:s1,rec,st=step(sys,s,hh);break
   except ValueError as ex:
    hh*=.5;retries+=1
    if n==23 or hh<5*max(p.L for p in sys.paths)/180.:failure=str(ex);break
  if failure:break
  t+=hh;s=s1;rows.append([st[k]for k in FKEY]);states.append(sx(s));nv.append(s['nv']);nd.append(s['nd']);x.append(s['x']);pr.append([[r[k]for k in PKEY]for r in rec]);F.append(np.concatenate([r['F']for r in rec]));vf.append(np.concatenate([r['vflux']for r in rec]));df.append(np.concatenate([r['diff']for r in rec]));
  if abs(t-target)<1e-8:
   # Comparator evaluates fixed initial geometry with current bulk B,
   # not a new gas reservoir or an assumed steady transient state.
   sb=dict(T=s['T'],P=s['P'],xv=s['xb']);rate,paths=k.series(e,ice0,sb,s['xb'],False) if ice0 and sys.alpha else (0.,[]);paths=paths[:len(sys.paths)];rate=sum(p['rate']for p in paths);rates=[r['z']*MW/hh for r in rec];out=[r['vflux'][-1]*MW/hh for r in rec];check.append(dict(t=t,frost=s['frost'],filmWater=s['filmWater'],bulkVapor=s['bulkVapor'],T=s['T'],P=s['P'],xb=s['xb'],interfaceRates=rates,bulkDeliveryRates=out,interfaceRate=sum(rates),bulkDeliveryRate=sum(out),quasiSteadyTotal=rate,quasiSteadyPaths=[p['rate']for p in paths],dS=s['S']-start['S']));idx+=1
  dt=min(hmax,max(h0,hh*growth))
  # If next target would leave an acoustic-size sliver, evenly repartition
  # the remaining interval instead of shrinking below pressure validity.
  if idx<len(targets):
   rem=targets[idx]-t;dt=min(dt,rem/max(1,math.ceil(rem/dt)))
  if len(rows)>15000:failure='archive budget (not physical stop)';break
 # Chunk archive includes exact prior state plus all finite fluxes.
 rows=np.array(rows).reshape(-1,len(FKEY));states=np.array(states).reshape(-1,len(SKEY));N=len(sys.volumes);M=len(sys.paths);nv=np.array(nv).reshape(-1,N);nd=np.array(nd).reshape(-1,N);x=np.array(x).reshape(-1,N);pr=np.array(pr).reshape(-1,M,len(PKEY));F=np.array(F).reshape(-1,N);vf=np.array(vf).reshape(-1,N);df=np.array(df).reshape(-1,N);files=[]
 for lo in range(0,max(1,len(rows)),300):
  hi=min(len(rows),lo+300);S0,NV0,ND0,X0=(sx(start),start['nv'],start['nd'],start['x'])if lo==0 else (states[lo-1],nv[lo-1],nd[lo-1],x[lo-1]);p=P/f'{name}-{lo//300:02}.npz';np.savez_compressed(p,S0=S0,NV0=NV0,ND0=ND0,X0=X0,flux=rows[lo:hi],state=states[lo:hi],nv=nv[lo:hi],nd=nd[lo:hi],x=x[lo:hi],path=pr[lo:hi],F=F[lo:hi],vf=vf[lo:hi],df=df[lo:hi]);files.append(dict(name=p.name,sha=sh(p),start=lo,end=hi));assert p.stat().st_size<900000
 ans=dict(name=name,source=source,system=asdict(sys),policy=asdict(e),start=dict(zip(SKEY,sx(start))),end=dict(zip(SKEY,sx(s))),initialNv=start['nv'].tolist(),initialNd=start['nd'].tolist(),targets=targets,h0=h0,hmax=hmax,accepted=t,steps=len(rows),retries=retries,failure=failure,netFrost=ice0-s['frost'],netFilm=s['filmWater']-start['filmWater'],netBulkVapor=s['bulkVapor']-start['bulkVapor'],Sgain=s['S']-start['S'],checkpoints=check,files=files);print(name,t,len(rows),'frost loss',ans['netFrost'],'film',ans['netFilm'],'bulk',ans['netBulkVapor'],'failure',failure,flush=True);return ans

def main():
 src=json.loads((D/'Q-255/results.json').read_text());rr={z['name']:z for z in src['runs']};runs=[];z=rr['reopen-axial'];e=get(z);warm=z['startB'];ice=z['f0'];short=[.002,.01,.1,1.,3.,6.,10.,30.,60.,120.,600.];long=short+[1800.,3600.]
 for name,grid,h0,hmax,targets in [('warm-axial',16,.002,5.,long),('warm-axial-refined',32,.001,2.5,long),('warm-axial-coarsegrid',8,.002,5.,short)]:
  sy,s=make(warm,ice,e,grid);runs.append(sim(name,sy,s,e,'Q255 reopen-axial startB',targets,h0,hmax))
 # Lateral-only finite conditional control isolates the ~5.86-s film
 # from the near-direct B-facing annular film. Same B total stocks.
 sy,s=make(warm,ice,e,32);sy=replace(sy,paths=sy.paths[:1]);nv0=warm['P']/(RU*warm['T'])*sy.volumes*warm['xv'];s=thermo(sy,nv0,ice);runs.append(sim('warm-lateral-only',sy,s,e,'Q255 reopen-axial startB, annular face inaccessible',short,.001,2.5))
 # No interface exchange, uniform finite B gas, same metastable wall.
 sy,s=make(warm,ice,e,16,alpha=0.);runs.append(sim('warm-inaccessible',sy,s,e,'Q255 reopen-axial startB alpha=0',short,.002,5.))
 # Cold actual B saturated with bulk ice; optional location-only seed.
 z=rr['cold-axial'];e=get(z);cold=z['startB'];ice=z['f0'];seed=e.capacity*.5
 for name,ss,pert in [('cold-empty',0.,0.),('cold-seeded',seed,0.),('cold-redistributed-vapor',seed,1.)]:
  sy,s=make(cold,ice,e,16,seed=ss,perturb=pert);runs.append(sim(name,sy,s,e,'Q255 cold-axial startB, seed/perturb from same finite B',short,.002,5.))
 (P/'results.json').write_text(json.dumps(dict(sourceQ255SHA=sh(D/'Q-255/results.json'),stateKeys=SKEY,pathKeys=PKEY,fluxKeys=FKEY,runs=runs),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
