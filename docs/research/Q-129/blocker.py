"""Reproduce actual N337 strict transport blockers independently of run.
Counterfactual single rejected trial diagnostic only; not appended to trajectory.
"""
from model import *
from verify import independent

def main():
 r=json.loads((P/'north337.json').read_text());raw=np.load(P/r['archive']);rows=[];arrays={}
 for label,idx,h,ii in [('first',0,1200,r['sourceIndex']+1),('last',-1,r['trialFailures'][-1][2],r['trialFailures'][-1][1])]:
  v=raw['states'][idx]; A,U,M=unpack(v);B,V,Z,s,stage,events=step(A,U,M,h,SOL[ii],strict=False);arrays[label+'_input']=v;arrays[label+'_stage']=stage;values=dict(zip(events,stage));
  for pair,old,new in [('H1',v,values['H1']),('V1',values['H1'],values['V1']),('V2',values['C3'],values['V2']),('H2',values['V2'],values['H2'])]:
   a=independent(old,True);b=independent(new,True);ds=b['S']-a['S'];tm=a['A'][:,:,:3].sum(2);pak=(FRACTION*tm.sum(1)-tm[:,0])*(-math.expm1(-RATE*h/2)) if pair[0]=='V' else np.zeros(N);rows.append(dict(trial=label,stage=pair,h=h,weightedS=float(W@ds),minS=float(min(ds)),maxS=float(max(ds)),bands=[dict(lat=float(lat[j]),weight=float(W[j]),S=float(ds[j]),lowerLoadedMassBefore=float(tm[j,0]),bulkIntoLower=float(pak[j]),loadedDBefore=float(a['D'][j]),loadedDAfter=float(b['D'][j]),temperatureBefore=a['T'][j].tolist(),temperatureAfter=b['T'][j].tolist())for j in range(N)]))
  assert min(v['weightedS'] for v in rows if v['trial']==label)<-1e-7
 np.savez_compressed(P/'blocker.npz',**arrays);(P/'blocker.json').write_text(json.dumps(dict(scope='rejected diagnostic only',rows=rows),indent=2,allow_nan=False));
 for z in rows:
  if z['weightedS']<0:print(z['trial'],z['stage'],z['weightedS'],min(z['bands'],key=lambda x:x['S']))
if __name__=='__main__':main()
