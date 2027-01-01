"""Finite observation window for ground CO2 persistence, not permanent cap proof.
All actual accepted endpoints Q165 onward; exact continuity and area weighting.
Q159 conditional fast equilibrium trajectory with one undifferentiated ground M stock.
"""
from pathlib import Path
import sys,json,numpy as np,hashlib
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'));from cached import q129 as q

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run():
 w=q.W;lat=q.lat;area=q.AREA;prev=None;gprev=None;dur=None;n=0;checks=0;previousStep=None;previousElapsed=None;rows=[];first=None;minima=np.full(q.N,np.inf);maxima=np.zeros(q.N);minEvents=[None]*q.N;maxEvents=[None]*q.N;transitions=[];capCrossings=[];transitionCount=np.zeros((q.N,2),dtype=int);onPositive=np.zeros(q.N,dtype=int);timePositive=np.zeros(q.N);raw={};curr=[]
 for version in (165,171,177,183,189,195,203,209,215,221,227,233,239,245,251,257,263,278):
  folder=P.parent/f'Q-{version}';d=json.loads((folder/'continue-index.json').read_text());start=n;assert d['status'] in ('complete','fail closed','bounded checkpoint');
  if previousElapsed is not None:assert d['sourceSteps']==previousStep and d['sourceElapsed']==previousElapsed;checks+=2
  for c in d['chunks']:
   f=folder/c['file'];assert sha(f)==c['sha'];checks+=1
   with np.load(f,allow_pickle=False) as ar:
    p=c.get('entryPrefix','');states=ar[p+'states'];rec=ar[p+'records'];assert len(states)==len(rec)+1
    if prev is None:
     first=states[0].copy();raw['initial']=first.copy();gprev=first[:,9].copy();minima=gprev.copy();maxima=gprev.copy();firstEvent=dict(Q=version,sol=c['sol'],endpoint=0,step=int(rec[0,4]),t=float(rec[0,0]),activeForcingLs=float(q.END[int(rec[0,2])]),kgm2=0.)
     for b in range(q.N):minEvents[b]=dict(firstEvent,kgm2=float(gprev[b]));maxEvents[b]=dict(firstEvent,kgm2=float(gprev[b]));raw[f'band{b:02}_min']=first.copy();raw[f'band{b:02}_max']=first.copy()
    else:assert np.array_equal(states[0],prev);checks+=1
    tlast=float(rec[0,0]);klast=int(rec[0,4]);assert tlast==c['start'];checks+=1
    for i,r in enumerate(rec):
     t,h,idx,rem,k=r;assert t==tlast and k==klast;checks+=2;tlast=t+h;klast=int(k)+1
     g=states[i+1,:,9];assert np.all(g>=0);checks+=1;n+=1
     event=dict(Q=version,sol=c['sol'],endpoint=i+1,step=klast,t=float(tlast),activeForcingLs=float(q.END[int(idx)]))
     for b in np.flatnonzero(g<minima):minima[b]=g[b];minEvents[b]=dict(event,kgm2=float(g[b]));raw[f'band{b:02}_min']=states[i+1].copy()
     for b in np.flatnonzero(g>maxima):maxima[b]=g[b];maxEvents[b]=dict(event,kgm2=float(g[b]));raw[f'band{b:02}_max']=states[i+1].copy()
     for b in np.flatnonzero((gprev>0)!=(g>0)):
      # Both raw accepted endpoints, exact positive stock classification; transient
      # substeps can contain earlier snow/deposition not visible at endpoints.
      transitionCount[b,int(g[b]>0)]+=1
      if not any(a['band']==int(b) and a['positiveAfter']==bool(g[b]>0) and ((a['Q']==278)==(version==278)) for a in transitions):
       key=f'change{len(transitions):03}';raw[key]=np.stack((states[i],states[i+1]));raw[key+'_record']=r.copy();transitions.append(dict(event,band=int(b),latitude=float(lat[b]),positiveAfter=bool(g[b]>0),before=float(gprev[b]),after=float(g[b]),rawKey=key))
     gn0=float(w[lat>0]@gprev[lat>0])*area;gs0=float(w[lat<0]@gprev[lat<0])*area;gn1=float(w[lat>0]@g[lat>0])*area;gs1=float(w[lat<0]@g[lat<0])*area
     if (gs0>gn0)!=(gs1>gn1):
      key=f'capCross{len(capCrossings):03}';raw[key]=np.stack((states[i],states[i+1]));raw[key+'_record']=r.copy();capCrossings.append(dict(event,rawKey=key,southDominantAfter=bool(gs1>gn1),northBeforeKg=gn0,southBeforeKg=gs0,northAfterKg=gn1,southAfterKg=gs1))
     onPositive+=(g>0);timePositive+=(g>0)*h;gprev=g.copy()
    prev=states[-1].copy();previousStep=klast;previousElapsed=tlast;assert previousStep==int(rec[-1,4])+1 and abs(previousElapsed-c['end'])<1e-8;checks+=2
    nc=float(w[lat>0]@gprev[lat>0]*area);sc=float(w[lat<0]@gprev[lat<0]*area);assert abs(nc/1e15-c['metrics']['caps'][0])<1e-12 and abs(sc/1e15-c['metrics']['caps'][1])<1e-12;checks+=2
    if version==278:curr.append(dict(sol=c['sol'],northKg=nc,southKg=sc,groundKgM2=gprev.tolist(),activeForcingIndex=c['calendarIndex'],activeForcingLs=float(q.END[c['calendarIndex']]),t=c['end']))
  assert previousElapsed==d['elapsed'] and previousStep==d['steps'];rows.append(dict(Q=version,steps=n-start,end=d['elapsed'],endStep=d['steps'],lastCompletedLs=d['comparisons'][-1]['Ls']))
 raw['final']=prev.copy();np.savez_compressed(P/'cap-extrema.npz',**raw);assert (P/'cap-extrema.npz').stat().st_size<800000
 result=dict(scope='actual accepted endpoint persistence only, Q165 source Ls349.970232 through Q278; no full annual cycle, no distinct permanent reservoir or material tracer. Lower envelope is retained stock magnitude, not identity or mass of perennial ice. TimeFraction uses right endpoint, not resolved intrastep duration.',checks=checks,endpoints=n,chain=rows,bands=[dict(latitude=float(lat[b]),initial=float(first[b,9]),final=float(prev[b,9]),min=float(minima[b]),max=float(maxima[b]),minEvent=minEvents[b],maxEvent=maxEvents[b],positiveEndpointCount=int(onPositive[b]),positiveEndpointFraction=float(onPositive[b]/n),weightedEndpointPositiveSeconds=float(timePositive[b]),alwaysPositiveInWindow=bool(minima[b]>0))for b in range(q.N)],northSouthGroundStockCrossings=capCrossings,positiveLowerEnvelopeNorthKg=float(w[lat>0]@minima[lat>0]*area),positiveLowerEnvelopeSouthKg=float(w[lat<0]@minima[lat<0]*area),firstHistoricalAndFirstCurrentTransitionsForEachBandDirection=transitions,allTransitionCountsByBand=transitionCount.tolist(),currentSols=curr)
 (P/'caps.json').write_text(json.dumps(result,indent=2,allow_nan=False));print('cap checks',checks,'endpoints',n,'persistent lower envelope',result['positiveLowerEnvelopeNorthKg'],result['positiveLowerEnvelopeSouthKg'],'transitions',len(transitions))
if __name__=='__main__':run()
