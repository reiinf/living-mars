"""Independent archived local replay parity and stage-defect report."""
from pathlib import Path
import hashlib, json, math
import numpy as np
P=Path(__file__).resolve().parent
keys=('q','C','s','N','Ng','V','vl','I','Sl'); checks=0
R=json.loads((P/'results.json').read_text())['cases'][0]

def ck(a):
 global checks
 a=np.asarray(a);checks+=a.size;assert np.all(a)
def near(a,b,tol=3e-14):ck(abs(a-b)<=tol*np.maximum(1.,np.maximum(abs(a),abs(b))))
def digest(x):return hashlib.sha256(b''.join(np.asarray(x[k],dtype='<f8').tobytes() for k in keys)).hexdigest()
def close_node(a,b):
 for i in range(len(a['q'])):
  wat=lambda x:[*x['V'][i],*x['vl'][i],*x['I'][i],x['s'][i,0],x['Sl'][i]]
  x,y=wat(a),wat(b);near(math.fsum([*x,*(-v for v in y)]),0.,tol=3e-14*max(1.,math.fsum(x)))
  N=lambda x:[*x['N'][i].ravel(),x['Ng'][i]]
  x,y=N(a),N(b);near(math.fsum([*x,*(-v for v in y)]),0.,tol=3e-14*max(1.,math.fsum(x)))
 ck(a['C']==b['C']);ck((b['I']>0)==(b['N'][:,:,2]>0));ck(b['N']>=0);ck(b['I']>=0);ck(b['vl']>=0);ck(b['Sl']>=0)

reports=[]
for j in (1,2):
    z=json.loads((P/f'local-macro{j}.json').read_text());ids=np.array(z['cells']);W=np.array(z['area']);rs=z['results'];ck(z['sourceOpening']==(R['openingDigest'] if j==1 else R['steps'][j-2]['digest']));ck(len(rs)==4)
    for f in z['files']:
     p=P/f['name'];ck(p.stat().st_size==f['bytes']);ck(hashlib.sha256(p.read_bytes()).hexdigest()==f['sha256'])
    with np.load(P/f'cloud100h1p5625-step{j}.npz') as x,np.load(P/f'local-macro{j}-h1.5625.npz') as y:
     for k in keys:ck(x[k][ids]==y[k]);ck(digest(x)==R['steps'][j-1]['digest'])
     for k,t in [('arrival','arrival'),('upper','fall'),('settledN','settledN'),('released','release'),('evaporated','evaporation'),('deposited','deposition')]:ck(x[k][ids]==np.array(rs[0][t]));
    for f in rs:
     h=f['h'];a=np.asarray(f['arrival']);L=np.asarray(f['lineageLower']);U=np.asarray(f['lineageUpper']);mix=np.asarray(f['mixedSensitivity']);ev=np.asarray(f['evaporation']);dep=np.asarray(f['deposition']);
     with np.load(P/f'local-macro{j}-opening.npz') as x,np.load(P/f'local-macro{j}-h{h:g}.npz') as y:
      close_node(x,y); stock=y['s'][:,0].astype(np.longdouble)+y['Sl'];openStock=x['s'][:,0].astype(np.longdouble)+x['Sl'];near(stock-openStock,a+dep-ev);ck(abs(y['Ng'].astype(np.longdouble)-x['Ng']-np.asarray(f['settledN']))<=3e-14*np.maximum(1.,y['Ng']))
      ck(L>=0);ck(U>=0);ck(L<=mix+1e-14);ck(mix<=U+1e-14);ck(U<=np.minimum(a,stock)+1e-14);ck(L+1e-14>=np.maximum(0,a-ev));ck(U+1e-14>=L)
    # Most costly first local pair necessary for each cell based solely on observed
    # arrival and settled-number defects, separate phase raw release check.
    cols=[]
    for k,i in enumerate(ids):
     a=np.array([r['arrival'][k] for r in rs]);n=np.array([r['settledN'][k] for r in rs]);release=np.array([r['release'][k] for r in rs]);de=np.divide(abs(np.diff(a)),a[1:],out=np.zeros(3),where=a[1:]>0);dn=np.divide(abs(np.diff(n)),n[1:],out=np.zeros(3),where=n[1:]>0);
     rn=np.sum(abs(np.diff(release,axis=0)),1);scale=np.sum(release[1:],1);dr=np.divide(rn,scale,out=np.where(rn>0,np.inf,0.),where=scale>0)
     accept=np.flatnonzero((de<=.02)&(dn<=.01));acceptN=np.flatnonzero((de<=.02)&(dn<=.01)&(dr<=.01));
     best=None if not len(accept) else float(rs[accept[0]+1]['h']);bestN=None if not len(acceptN) else float(rs[acceptN[0]+1]['h']);cols.append(dict(cell=int(i),arrivalKg=(a*W[k]).tolist(),arrivalDefectRelative=de.tolist(),settledCountDefectRelative=dn.tolist(),releaseDefectRelative=[None if not np.isfinite(x) else float(x) for x in dr],suggestedFineHTransport=best,suggestedFineHIncludingRelease=bestN,finestLabelKg=[rs[-1]['lineageLower'][k]*W[k],rs[-1]['lineageUpper'][k]*W[k]],finestPerfectMixKg=rs[-1]['mixedSensitivity'][k]*W[k]))
    reports.append(dict(macro=j,localParityAllNineArraysBitwise=True,localParitySixTransactionLedgersBitwise=True,columns=cols,operatorChecks=sum(x['assertions'] for x in rs),localCPU=sum(x['cpu'] for x in rs),maxFilesize=max(x['bytes'] for x in z['files'])))
# A deterministic work geometry comparison, not guaranteed runtime. Include all tested fine candidates.
# Full 320 cells at .1953125 vs 320 at 1.5625 plus four selected at .78125/.390625/.1953125.
full=320*512;candidate=320*64+4*(128+256+512);out=dict(status='PASS',checks=checks,reports=reports,cellSubcycleCountsPerMacro={'uniformFinest':full,'fullH1p5625PlusFourCandidateRefinements':candidate,'fraction':candidate/full},scope='Only four selected local columns, independent within macro, checked from actual full-grid bank; potential work reduction not actual adaptive global test or CPU speedup')
(P/'local-verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
