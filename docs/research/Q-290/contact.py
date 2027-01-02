"""Independent resistance diagnostic from the actual archived Q282 contact
geometry, not a new field temperature prediction or new material law."""
from pathlib import Path
import hashlib,json,numpy as np,math
P=Path(__file__).resolve().parent;D=P.parent
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
meta=next(r for j in (D/'Q-188').glob('results-*.json')for r in json.loads(j.read_text())['cases']if r['label']=='large_hot');src=meta['source'];orig=np.load(D/'Q-188/large_hot.npz');assert sha(D/'Q-188/large_hot.npz')==meta['archiveSHA'];p=D/'Q-170'/f"{meta['sourceArchive']}.npz";z=np.load(p);dz=z['dz'];lam=src['lambdaSoil'];cvol=1.008e6;srcCV=src['rho']*src['cp'];Rs=.5*(src['depth']/src['n'])/src['k'];Rg=.5*src['bottomDz']/lam;ea=math.sqrt(lam*cvol);eb=math.sqrt(src['k']*srcCV)
rows=[];N=0
for j in sorted((D/'Q-282').glob('*.json')):
 if j.name in ('summary.json','verification.json','restart-verification.json'):continue
 a=json.loads(j.read_text());f=j.parent/a['file'];assert sha(f)==a['sha'];b=np.load(f)
 if not a['source']:continue
 Td=np.r_[b['initialTD0'][0,a['index']],b['TD0'][:,0,a['index']]];Ts=np.r_[b['initialT0'][0],b['T0'][:,0]];face=(Rs*Td+Rg*Ts)/(Rg+Rs);F=(Ts-Td)/(Rg+Rs);Fsoil=(face-Td)/Rg;Fsource=(Ts-face)/Rs
 chk=float(np.max(abs(Fsoil-Fsource)));assert chk<2e-12;assert np.max(abs(Fsoil-F))<2e-12;assert np.all(face>=np.minimum(Td,Ts))and np.all(face<=np.maximum(Td,Ts));assert np.all(face>350.);N+=4*len(face)
 # Archived accepted dry means remain supported; local implied face is not
 # independently validated. Face interpolation is the one consistent with
 # the inherited pair's constant half-cell thermal resistance.
 assert max(Td)<=350.;rows.append(dict(case=a['name'],sourceSHA=a['sha'],states=len(face),initialFaceK=float(face[0]),lastFaceK=float(face[-1]),minFaceK=float(min(face)),maxFaceK=float(max(face)),maxReceiverCellK=float(max(Td)),localFluxMinWm2=float(min(F)),localFluxMaxWm2=float(max(F)),maxFaceFluxResidual=chk))
transient=[]
for i in (0,2,4):
 cold=float(orig['TD'][0,i]);hot=float(orig['T'][0]);face=(ea*cold+eb*hot)/(ea+eb);transient.append(dict(index=i,coldK=cold,hotK=hot,conditionalInitialSemiInfiniteContactK=face))
scales=[]
for sec in (300.,600.,1200.,7200.):scales.append(dict(seconds=sec,soilLength2sqrtAlphaT=2*math.sqrt(lam/cvol*sec),sourceLength2sqrtAlphaT=2*math.sqrt(src['k']/srcCV*sec)))
rr=dict(scope='inherited finite-volume algebra: local implied face, not measured nor actually solved phase',checks=N,soilHalfResistance=Rg,sourceHalfResistance=Rs,soilEffusivity=ea,sourceEffusivity=eb,soilCv=cvol,sourceCv=srcCV,sourceThickness=src['depth'],deepColumnThickness=float(dz[1:].sum()),semiInfiniteConditional=transient,earlyScale=scales,rows=rows)
(P/'contact-results.json').write_text(json.dumps(rr,indent=2,allow_nan=False)+'\n');print(json.dumps(rr,indent=2))
