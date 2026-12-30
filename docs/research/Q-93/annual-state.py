"""Actual seasonal state inventories, not entropy generation of open radiation."""
from pathlib import Path
import numpy as np,json,hashlib
import model as m
P=Path(__file__).parent
def read(p):
 j=json.loads((p/'adjusted-series-manifest.json').read_text());a=[]
 for c in j['chunks']:
  f=p/c['name'];assert hashlib.sha256(f.read_bytes()).hexdigest()==c['sha'];a.append(np.load(f)['columns'])
 return np.concatenate(a)
F=m.q70.forcing(18,1374);gamma=F['noncondensables']['n']/F['noncondensables']['b'];W=np.asarray([v['w'] for v in F['grid']],dtype=np.longdouble);soil=250*np.sqrt(F['yearDays']*86400/np.pi)
def budget(Y):
 n=18;cl,il,cu,iu,frost,Tg,Tl,Tu,*_=[Y[:,1+n*j:1+n*(j+1)] for j in range(18)]
 C=np.stack((cl,cu),-1);I=np.stack((il,iu),-1);T=np.stack((Tl,Tu),-1);H=(C+I)*m.CP*(T-m.TR);A=np.stack((C,I,H),-1).reshape(-1,2,3)
 Sa=m.entropy_column(A,gamma).reshape(-1,n);Ss=m.entropy_interface(A,gamma).reshape(-1,n)
 assert np.all((frost==0)|((Tg>=85)&(Tg<=200)))
 Sg=m.ground_entropy(Tg.ravel(),frost.ravel(),np.full(Tg.size,soil)).reshape(-1,n)
 Ug=soil*(Tg-m.TR)+frost*m.q70.hs(np.clip(Tg,85,200));airH=H.sum(-1)
 def weighted(v):return v.astype(np.longdouble)@W
 def summary(v):
  a=weighted(v);return dict(min=float(a.min()),max=float(a.max()),mean=float(a.mean()),range=float(np.ptp(a)))
 return {name:summary(x) for name,x in [('gasCO2KgM2',cl+cu),('frostCO2KgM2',frost),('inertKgM2',il+iu),('airHJm2',airH),('groundUJm2',Ug),('combinedEJm2',airH+Ug),('airColumnS_Jm2K',Sa),('groundS_Jm2K',Sg),('combinedS_Jm2K',Sa+Sg),('sameInterfaceProxyS_Jm2K',Ss)]}
out=dict(sourceSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),Q87packet=budget(read(P.parent/'Q-87')),Q93entropySafe=budget(read(P)),note='Final-year open-system states (fixed references in both); absolute gas and ground component S reference-dependent, not entropy production; no photon entropy. Only total C/I and combined energy ledger physically conserved during closed internal substeps.')
(P/'annual-state.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
