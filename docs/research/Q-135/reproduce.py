"""Exact Q129 rejected trial and corrected independent bounded restart."""
from model import *

def main():
 old=json.loads((D/'Q-129/north337.json').read_text());archive=np.load(D/'Q-129'/old['archive']);results=[];raw={}
 for name,idx,ii,h in [('first',0,old['sourceIndex']+1,1200.),('last',-1,old['trialFailures'][-1][1],75.)]:
  inp=archive['states'][idx];A,U,M=q129.unpack(inp)
  try:q129.step(A,U,M,h,q129.SOL[ii],strict=True);raise AssertionError('missing Q129 entropy blocker')
  except ValueError as ex:reason=str(ex)
  expected=old['trialFailures'][0 if idx==0 else -1][3];assert reason==expected
  B,V,Z,s,st,keys=q129.step(A,U,M,h,q129.SOL[ii],strict=False);raw[name+'_input']=inp;raw[name+'_oldStages']=st
  for hs in ([h]if idx==0 else [75.,600.,1200.]):
   B,V,Z,s,st,keys,calls=step(A,U,M,hs,q129.SOL[ii],strict=True);key=name+str(int(hs));raw[key+'_newStages']=st;results.append(dict(trial=name,secondsBefore=0 if idx==0 else 525.,h=hs,oldReason=reason,transportSMin=s['transportSmin'],densityPost=s['densityPost'],dC=s['dC'],dNC=s['dNC'],dE=s['dE'],calls=calls))
  print(name,reason,[(r['h'],r['transportSMin'],r['densityPost'],[(v[-1]['proposed'],v[-1]['actual'],v[-1]['derivative0'])for v in r['calls']])for r in results if r['trial']==name],flush=True)
 np.savez_compressed(P/'reproduce.npz',**raw);(P/'reproduce.json').write_text(json.dumps(results,indent=2,allow_nan=False))
if __name__=='__main__':main()
