"""Actual Q81 archived season held-out packet adjustment and geometry oracle."""
import model as m
import json,numpy as np,hashlib
from pathlib import Path
P=Path(__file__).parent
manifest=json.loads((P.parent/'Q-81/asymmetric-series-manifest.json').read_text())
Y=[]
for c in manifest['chunks']:
 p=P.parent/'Q-81'/c['name'];assert hashlib.sha256(p.read_bytes()).hexdigest()==c['sha'];Y.append(np.load(p)['columns'])
Y=np.concatenate(Y);n=18;rows=[Y[:,1+n*j:1+n*(j+1)] for j in range(18)]
cl,il,cu,iu,Frost,Ts,Tl,Tu,Pt,Pc,Pu,EFl,EFu,EFcol,Dep,Z,DL,DU=rows
F=m.q70.forcing(18,1374);gamma=F['noncondensables']['n']/F['noncondensables']['b'];W=np.array([x['w'] for x in F['grid']]);lat=np.array([x['lat'] for x in F['grid']]);C=np.stack((cl,cu),axis=-1);I=np.stack((il,iu),axis=-1);T=np.stack((Tl,Tu),axis=-1);A=np.stack((C,I,(C+I)*m.CP*(T-m.TR)),axis=-1).reshape(-1,2,3)
B,s=m.adjust(A,gamma)
ss,Ta,ps,pi,pc,pu,nc,col=m.vars(B,gamma);z,*_=m.geometry(B,gamma)
lower=nc[:,0].reshape(-1,n)/.043;column=col.reshape(-1,n)/.043;z=z.reshape(-1,n)
before=m.contrast(A,gamma).reshape(-1,n);after=m.contrast(B,gamma).reshape(-1,n);ec=m.entropy_column(B,gamma)-m.entropy_column(A,gamma)
reports=[]
for pole,mask in [('N',lat>=50),('S',lat<=-50)]:
 wt=np.broadcast_to(W,Frost.shape)*((Frost>1)&mask);den=wt.sum()
 reports.append(dict(pole=pole,unstableBefore=float(wt[before>2e-13].sum()/den),unstableAfter=float(wt[after>2e-13].sum()/den),pairedBefore=float(wt[(EFl>=6)&(EFl<=9)&(EFcol>=1)&(EFcol<=2)&(Z<2000)].sum()/den),pairedAfter=float(wt[(lower>=6)&(lower<=9)&(column>=1)&(column<=2)&(z<2000)].sum()/den),maxSurfaceEF=float(lower[wt>0].max()),minColumnEntropyGain=float(ec.reshape(-1,n)[wt>0].min())))
out=dict(sourceSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),Q81manifest=hashlib.sha256((P.parent/'Q-81/asymmetric-series-manifest.json').read_bytes()).hexdigest(),samples=len(A),adjustStats=s,postMax=float(after.max()),regions=reports,pressureAbs=float(np.max(abs(ps.reshape(-1,n)-Pt))),columnEFAbs=float(np.max(abs(column-EFcol))),notes='One frozen entropy-safe heat or packet step only, ground phase not re-equilibrated, not the seasonal trajectory.')
(P/'heldout.json').write_text(json.dumps(out,indent=2));print(out)
