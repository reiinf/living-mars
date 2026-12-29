"""Reproduce the external checks and cross-solve the candidate. Pure Python stdlib+Node.
python check.py /path/to/solver/finite-carbon.mjs [output.json] (run in this folder).
"""
import itertools,json,pathlib,subprocess,sys,random,math,hashlib,statistics
from independent import psolve,primary_score,warm_k
HERE=pathlib.Path(__file__).resolve().parent
def run():
  kernel=pathlib.Path(sys.argv[1]).resolve(); rnd=random.Random(920261229)
  full={"K0":.05,"K1":10**-6.15,"K2":10**-9.73,"Kw":10**-13.8}; physical=full|{"K1":0,"K2":0}
  standard=dict(pressureAtm=.2,gasCO2Mol=.1,nonCO2DryMol=.045,waterVaporMol=.005,waterKg=10.)
  def ca(name,q,k=full):
    return [dict(name=name,q=q,k=k,law=law) for law in ('piston','rigid','imposed')]
  cases=ca('analytical physical-neutral',standard,physical)+ca('K0=0 branch',standard,full|{'K0':0})+ca('uncharged baseline',standard)
  for qname,q in [('pure collapse',standard|{'nonCO2DryMol':0,'waterVaporMol':0,'gasCO2Mol':.0001}),
                  ('pure residual gas',standard|{'nonCO2DryMol':0,'waterVaporMol':0,'gasCO2Mol':1}),
                  ('unbuffered source as dry',standard|{'waterKg':0,'NaOHmol':.002}),
                  ('no carbon and finite basic charge',standard|{'gasCO2Mol':0,'NaOHmol':.001}),
                  ('no carbon and finite chloride excess',standard|{'gasCO2Mol':0,'HClmol':.001}),
                  ('outgassing, dissolved neutral initial',standard|{'gasCO2Mol':.001,'liquidCarbonMol':.222,'NaOHmol':.002}),
                  ('matched acid and base',standard|{'NaOHmol':.002,'HClmol':.002}),
                  ('water nearly depleted',standard|{'waterKg':1e-7,'dissolvedSaltKg':2e-8}),
                  ('dominant yet finite carbon gas',standard|{'nonCO2DryMol':.0000003,'waterVaporMol':.0000002,'NaOHmol':.005})]:
    cases+=ca(qname,q)
  # Synthetic closed/nonideal-support-agnostic controls, not asserted measurements:
  # Pressure range from cold tenuous Mars to lab near 1 atm; random controls include nonzero initial DIC and salt.
  for i in range(84):
    w=10**rnd.uniform(-6,1.4); n=10**rnd.uniform(-9,2); q=dict(pressureAtm=10**rnd.uniform(-3,.5),gasCO2Mol=n,
      nonCO2DryMol=10**rnd.uniform(-10,1.5),waterVaporMol=10**rnd.uniform(-12,.5),waterKg=w,
      HClmol=0,NaOHmol=0,dissolvedSaltKg=w*10**rnd.uniform(-4,-.54),drySaltKg=10**rnd.uniform(-10,-2),
      liquidCarbonMol=w*10**rnd.uniform(-10,-2))
    q[rnd.choice(['HClmol','NaOHmol'])]=w*10**rnd.uniform(-8,-1.2)
    k=dict(K0=10**rnd.uniform(-2.2,-.8),K1=10**rnd.uniform(-7.3,-5.7),K2=10**rnd.uniform(-10.8,-9.2),Kw=10**rnd.uniform(-15.3,-13.7))
    cases+=ca('generated%02d'%i,q,k)
  d=json.loads((HERE/'ix-domain.json').read_text())
  ix=[row for row in d['samples']['age101.3046'] if row['id']=='valles'][0]
  q=dict(pressureAtm=ix['pMbar']/1013.25,gasCO2Mol=ix['nCO2InitialMol'],nonCO2DryMol=ix['otherDryPlusVaporMol'],waterVaporMol=0,waterKg=ix['waterKgM2'])
  # B aggregated here, including vapor; equivalent for a single isothermal gas-law comparison, no flux interpretation.
  natk=full|{'K0':warm_k(ix['tC'],ix['saltMolKg'])}
  cases+=ca('IX101-Valles neutral-only lab control',q,natk|{'K1':0,'K2':0})
  for name,add in [('baseline',{}),('plus1mM',{'NaOHmol':.001*q['waterKg']}),('minus1mM',{'HClmol':.001*q['waterKg']})]:
      cases+=ca('IX101-Valles counterfactual '+name,q|add,natk)
  oracle=[psolve(c['q'],c['k'],c['law']) for c in cases]
  obs=json.loads(subprocess.run(['node',str(HERE/'probe.mjs'),str(kernel)],input=json.dumps(cases),text=True,capture_output=True,check=True).stdout)
  errors=[];field_errors={}
  for c,e,o in zip(cases,oracle,obs):
    for key in ('aqMol','CO2star','HCO3','CO3','H','OH','freeWaterKg','finalGasCO2Mol','gasCO2PartialAtm','equivalentAqueousPressureAtm','pHm','phase'):
      x,y=e[key],o[key]
      if x is None or y is None or isinstance(x,str):
         if x!=y:errors.append((c['name'],c['law'],key,x,y))
         continue
      abs_err=abs(x-y); denom=max(abs(x),1e-24); rel=abs_err/denom
      prev=field_errors.setdefault(key,dict(maxAbs=0.,maxRelativeAbove1e_18=0.))
      prev['maxAbs']=max(prev['maxAbs'],abs_err)
      if abs(x)>1e-18:prev['maxRelativeAbove1e_18']=max(prev['maxRelativeAbove1e_18'],rel)
      if abs_err>(1e-19 +2e-9*abs(x) if key!='pHm' else 2e-9):
         errors.append((c['name'],c['law'],key,x,y))
    # Independent atom totals from original physical inputs (including strong acid/base); formal CO2* basis.
    pi=c['q']; lhs=pi['gasCO2Mol']+pi.get('liquidCarbonMol',0); wm=.01801528;u=pi.get('NaOHmol',0);v=pi.get('HClmol',0)
    if c['law']!='imposed' and pi['waterKg']:
      H0=2*pi['waterKg']/wm+u+v; Hf=2*o['freeWaterKg']/wm+o['H']+o['OH']+o['HCO3']
      O0=pi['waterKg']/wm+2*lhs+u; Of=o['freeWaterKg']/wm+o['OH']+2*(o['CO2star']+o['finalGasCO2Mol'])+3*(o['CO3']+o['HCO3'])
      for key,x,y in [('atomH',H0,Hf),('atomO',O0,Of)]:
        rel=abs(x-y)/x;rec=field_errors.setdefault(key,dict(maxRelative=0.));rec['maxRelative']=max(rec['maxRelative'],rel)
        if rel>1e-11:errors.append((c['name'],c['law'],key,x,y))
  numeric=[{'case':c['name'],'law':c['law'],'oracle':{key:e[key] for key in ['CO2star','HCO3','CO3','aqMol','pHm','gasCO2PartialAtm','finalGasCO2Mol','phase']}} for c,e in zip(cases,oracle) if c['name'].startswith('IX101') or c['name'] in ('analytical physical-neutral','pure collapse')]
  prim=primary_score(); scores={}
  for t in (0,25,50):
     vals=[x['error_pct'] for x in prim['saline'] if x['T_C']==t]; scores[f'HeMorse{t}C']=dict(n=len(vals),medianAbsPct=statistics.median(map(abs,vals)),minPct=min(vals),maxPct=max(vals),over5pct=sum(abs(x)>5 for x in vals))
  vals=[v for x in prim['historical_pure_water'] for v in x['error_pct_bounds']]
  scores['HantzschVagt']=dict(n=6,minPct=min(vals),maxPct=max(vals),belowWithinEntireDensityEnvelope=sum(x['error_pct_bounds'][1]<0 for x in prim['historical_pure_water']))
  return dict(reference=str(kernel.name),testedSolverSHA256=hashlib.sha256(kernel.read_bytes()).hexdigest(),numberOfCases=len(cases),caseSeed=920261229,
     numericalFailures=errors,independentNumericTolerance='1e-19 absolute + 2e-9 relative for amount/pressure; 2e-9 pHm; atoms 1e-11 relative',
     maxDifference=field_errors,selectedBenchmarks=numeric,IX101VallesK0Conditional=natk['K0'],
     empirical=prim,empiricalScores=scores,notes='Free-molal negative-log is not measured electrode/activity pH. IX101 Valles uses HD K0 but synthetic K1,K2,Kw for counterfactuals except physical-only control. No canonical pH, flux, minerals or carbon debit.')
if __name__=='__main__':
  d=run();out=json.dumps(d,indent=2,allow_nan=False); (pathlib.Path(sys.argv[2]).write_text(out+'\n') if len(sys.argv)>2 else print(out))
  if d['numericalFailures']:raise SystemExit('Oracle comparison failed: '+str(d['numericalFailures'][:4]))
