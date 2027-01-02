"""Finite two-macro forcing bracket, exact historical opening, different
time partitions. Conditional numerical sensitivity, not new trajectory,
not retuning or replacing any accepted historical frame."""
from audit import P,q,W,G,ext,SCALARS,iv
from retention import read,sha
import numpy as np,json
def run():
 d=json.loads((P/'continue-index.json').read_text());dip=json.loads((P/'pressure-dip.json').read_text())
 a,b,c=dip['rows'];sol=a['sol'];chunk=d['chunks'][sol-1];s,r,rt=read(P,chunk);i=a['localStep']
 assert b['localStep']==i+1 and r[i,1]==r[i+1,1]==1200 and r[i,2]==r[i+1,2]
 with np.load(P/chunk['file'],allow_pickle=False)as f:histStats=f[chunk.get('entryPrefix','')+'stats']
 solar=q.SOL[int(r[i,2])];initial=s[i].copy()
 z0=iv.independent(initial,True);band=int(np.flatnonzero(q.lat==85)[0]);raw={};out=[];checks=0
 # Exact same forcing bracket and initial finite stock; no parameter changes.
 for h in (1200.,600.,300.,150.):
  states=[initial.copy()];rows=[];net=0.;last=z0;maxMass=0.;maxEnergy=0.;maxCumulative=0.;status='complete';reason=None
  for k in range(int(2400/h)):
   try:B,V,Z,st,stage,keys,*_=ext.step(*q.unpack(states[-1]),h,solar,strict=True,conditional=True,extend=True)
   except (ValueError,FloatingPointError) as ex:status='fail closed';reason=str(ex);break
   end=q.pack(B,V,Z);cur=iv.independent(end,True);net+=st['net'];delta=cur['book']-z0['book'];mass=float(np.max(abs(delta[:2])));eres=float(cur['book'][2]-last['book'][2]-st['net']);cum=float(delta[2]-net);maxMass=max(maxMass,mass);maxEnergy=max(maxEnergy,abs(eres));maxCumulative=max(maxCumulative,abs(cum))
   assert mass<1e-8 and abs(eres)<2e-6 and abs(cum)<2e-4;checks+=3
   p0=float(W@last['Ps']);p1=float(W@cur['Ps'])
   dd=dict(zip(keys,stage));za=iv.independent(dd['P2'],True);zb=iv.independent(dd['C3'],True)
   pcJump=float(zb['pc'][band,0]-za['pc'][band,0])
   rows.append(dict(step=k,h=h,PbeforePa=p0,PafterPa=p1,deltaPa=p1-p0,N85GroundBefore=float(states[-1][band,9]),N85GroundAfter=float(end[band,9]),N85C3PartialPressureJumpPa=pcJump,netExternalEnergyJm2=st['net']))
   if h==1200:
    assert np.array_equal(end,s[i+k+1]) and np.array_equal(np.array([st[n] for n in SCALARS]+st['contacts']),histStats[i+k]);checks+=2
   states.append(end);last=cur
  vals=[v['deltaPa']for v in rows];raw[f'h{int(h)}_states']=np.array(states)
  out.append(dict(h=h,status=status,reason=reason,coveredSeconds=len(rows)*h,negativeSteps=sum(x<0 for x in vals),minStepDeltaPa=min(vals)if vals else None,totalDeltaPa=float(W@(last['Ps']-z0['Ps'])),maxN85C3JumpPa=max([x['N85C3PartialPressureJumpPa']for x in rows],default=0),finalN85KgM2=float(states[-1][band,9]),maxMassResidualKgM2=maxMass,maxStepEnergyResidualJm2=maxEnergy,maxCumulativeEnergyResidualJm2=maxCumulative,rows=rows))
 np.savez_compressed(P/'dip-sensitivity.npz',**raw)
 (P/'dip-sensitivity.json').write_text(json.dumps(dict(scope="different finite time partitions over same 2400s forcing bracket and exact opening; no changes to accepted history; baseline byte-equivalent to both historical steps, comparison not convergence proof",sourceIndexSha=sha(P/'continue-index.json'),openingSol=sol,openingLocalStep=i,forcingIndex=int(r[i,2]),forcingEndLs=float(q.END[int(r[i,2])]),checks=checks,cases=out),indent=2,allow_nan=False))
 print([(x['h'],x['status'],x['negativeSteps'],x['totalDeltaPa'],x['finalN85KgM2'],x['maxN85C3JumpPa'])for x in out])
if __name__=='__main__':run()
