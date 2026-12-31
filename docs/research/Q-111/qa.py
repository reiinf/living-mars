"""Independent raw window state/stock/energy reconstruction and necessary-bound QA."""
import numpy as np,json,hashlib
from pathlib import Path
from scipy.optimize import brentq
import model as q
P=q.P;m=q.m;N=q.N;W=q.W;g=q.g;C=q.C;G=q.G;lat=q.lat;AREA=q.AREA
def decode(row):
 U=row[:N];A=row[N:7*N].reshape(N,2,3);M=row[7*N:8*N];T=row[8*N:]
 s=A[:,:,:2].sum(2);Ta=m.TR+A[:,:,2]/(s*m.CP);ps=G*s.sum(1);pi=G*s[:,1];R=m.q70.RT*(A[:,:,0]+g*A[:,:,1])/s
 nc=g*A[:,:,1]/(A[:,:,0]+g*A[:,:,1]);nc0=g*A[:,0,1]/(A[:,0,0]+g*A[:,0,1]);cn=g*A[:,:,1].sum(1)/(A[:,:,0].sum(1)+g*A[:,:,1].sum(1))
 z=R[:,0]*Ta[:,0]/G*np.log(ps/pi);rhoL=pi/(R[:,0]*Ta[:,0]);rhoU=pi/(R[:,1]*Ta[:,1]);d=(rhoU-rhoL)/np.maximum(rhoL,rhoU)
 Uf=C*(T-m.TR)+M*m.q70.hs(np.clip(T,85,200))
 assert np.max(abs(U-Uf))<1e-4 and np.min(A[:,:,:2])>=0 and np.min(M)>=0
 assert np.min(Ta)>=80 and np.max(Ta)<=400 and np.all((M==0)|((T>=85)&(T<=200)))
 return dict(U=U,A=A,M=M,T=T,Ta=Ta,ps=ps,pi=pi,ef=nc0/.043,cn=cn/.043,z=z,d=d,Ctotal=(A[:,:,0].sum(1)+M).astype(np.longdouble)@W.astype(np.longdouble),Itotal=A[:,:,1].sum(1).astype(np.longdouble)@W.astype(np.longdouble),E=(U+A[:,:,2].sum(1)).astype(np.longdouble)@W.astype(np.longdouble),Uferr=float(np.max(abs(U-Uf))))
r=json.loads((P/'results.json').read_text());man=json.loads((P/'manifest.json').read_text());cases=r['cases'];checks=0;worst=dict(C=0.,NC=0.,E=0.,frost=0.,density=0.,ground=0.,archiveU=0.,archiveSpecies=0.,archiveTemp=0.,archiveFrost=0.,metric=0.,phaseLedger=0.)
assert r['modelSha']==q.sha(P/'model.py') and r['phaseVariantSha']==q.sha(P/'latent-variant.py')
assert len(cases)==len(r['windows'])*len(r['configs'])
def test(v,a,b=0.):
 assert abs(a)<=v,(a,v);return 1
by={(v['window'],v['config']):v for v in cases}
for e in man:
 path=P/e['name'];assert path.stat().st_size==e['bytes']<800000 and q.sha(path)==e['sha']
 data=np.load(path);assert set(data.files)==set(e['arrays'])
 for k,v in e['arrays'].items():
  a=data[k];assert list(a.shape)==v['shape'] and hashlib.sha256(a.tobytes()).hexdigest()==v['sha'];checks+=2
 for key in data.files:
  if not key.endswith('_states'):continue
  prefix=key[:-7];window,cfg=prefix.split('_',1);case=by[window,cfg];assert case['status']!='fail closed'
  rows=data[key];st=data[prefix+'_stage_scalar'];bands=data[prefix+'_stage_band'];assert len(rows)==5 and len(st)==len(bands)==case['accepted']
  vals=[decode(x)for x in rows];a,b=vals[0],vals[-1];ix=int(np.argmin(abs(lat-case['lat'])))
  cn=float(b['Ctotal']-a['Ctotal']);inn=float(b['Itotal']-a['Itotal']);en=float(b['E']-a['E']-st[:,0].sum())
  fr=np.max(abs(b['M']-a['M']-bands[:,3,:].sum(0)))
  worst['C']=max(worst['C'],abs(cn));worst['NC']=max(worst['NC'],abs(inn));worst['E']=max(worst['E'],abs(en));worst['frost']=max(worst['frost'],fr)
  worst['ground']=max(worst['ground'],max(x['Uferr']for x in vals))
  checks+=test(1e-8,cn)+test(1e-8,inn)+test(1e-4,en)+test(1e-8,fr)+test(1e-4,st[:,1].max())+test(1e-4,st[:,1].min())
  assert np.min(st[:,4:7])>=-1e-7 and np.all(bands[:,4,:]>=0) # accepted stage guards and latent debit
  if cfg!='noConvDiagnostic':
   d=max(float(s['d'].max())for s in vals);worst['density']=max(worst['density'],d);assert d<2.005e-13
  calc=[(b['ef'][ix],case['endEF']),(b['cn'][ix],case['endColumnEF']),(b['z'][ix],case['endHeight']),(b['d'][ix],case['endContrast']),(b['ps']@W,case['endP']),(b['M'][ix],case['endFrost'])]
  valsCap=np.array([b['M'][lat>0]@W[lat>0],b['M'][lat<0]@W[lat<0]])*AREA/1e15
  calc+=list(zip(valsCap,case['endCaps']))
  worst['metric']=max(worst['metric'],max(abs(x-y)for x,y in calc))
  for x,y in calc:checks+=test(1e-10,x-y)
  # Exact original row binding and full checkpoint parity for baseline all 4 macros.
  j=q.find(case['targetLs'])
  orig=q.initial(j);assert np.array_equal(rows[0],q.pack_result(*orig,j))
  if cfg=='baseline':
   for k,v in enumerate(vals):
    U,A,M,T=q.initial(j+k)
    pu=np.max(abs(v['U']-U));pa=np.max(abs(v['A'][:,:,:2]-A[:,:,:2]));pt=np.max(abs(v['T']-T));pf=np.max(abs(v['M']-M))
    worst['archiveU']=max(worst['archiveU'],pu);worst['archiveSpecies']=max(worst['archiveSpecies'],pa);worst['archiveTemp']=max(worst['archiveTemp'],pt);worst['archiveFrost']=max(worst['archiveFrost'],pf)
    checks+=test(2e-6,pu)+test(1e-9,pa)+test(1e-9,pt)+test(1e-9,pf)
# Independent phase endpoint variant λ=1 parity of actual Q105 (new knob must not change Q105).
for _,name,L,_ in q.WINDOWS:
 j=q.find(L);U,A,M,T=q.initial(j)
 rng=np.random.default_rng(j);U=U+rng.uniform(-2e4,2e4,size=N)
 x=m.donor_phase(U,A,M,C,g);y=q.variant.solve(m,U,A,M,C,g,latent_fraction=1.)
 for i in range(7):
  assert np.array_equal(x[i],y[i]);checks+=1
# Independent analytical cap pressure and MCS required NC/stability bound from saved
# observation source, with scalar root test on selected actual rows.
bounds=json.loads((P/'bounds.json').read_text());obs=json.loads((q.D/'Q-81/observations.json').read_text())
for v in bounds['capMassPressureConstraint']:
 a=v['minimumExcessE15']*1e15;checks+=test(1e-10,G*a/AREA-v['minimumExtraGasWeightPa'])
for r0 in bounds['nearSurfaceNCBounds']:
 la,L,target=r0['lat'],r0['Ls'],r0['targetApprox'];ix=int(np.argmin(abs(lat-la)));j=q.find(L);U,A,M,T=q.initial(j);S=A[ix,:,:2].sum(1);It=A[ix,:,1].sum();f=target*.043
 # Independent brent root on mass replacement, not same explicit equation as bounds.py.
 il=brentq(lambda v:g*v/(S[0]+(g-1)*v)-f,0.,S[0]);iu=It-il
 assert 0<=iu<=S[1]
 Rl=m.q70.RT*(S[0]+(g-1)*il)/S[0];Ru=m.q70.RT*(S[1]+(g-1)*iu)/S[1];Tl0=m.TR+A[ix,0,2]/(m.CP*S[0]);Tu0=m.TR+A[ix,1,2]/(m.CP*S[1])
 # Solve equality of inverse densities with exact energy-preserving heat transfer.
 h=brentq(lambda p:Rl*(Tl0-p/(m.CP*S[0]))-Ru*(Tu0+p/(m.CP*S[1])),0.,.99*m.CP*S[0]*Tl0)
 newTl=Tl0-h/(m.CP*S[0]);formula=(S[0]*Tl0+S[1]*Tu0)/(S[0]+S[1]*Rl/Ru)
 checks+=test(1e-10,newTl-formula)
# Independent upper conditional saturation targets using pressure and actual mass,
# not the same closed-form solver as bounds.py; sample actual held-out supersat rows.
data=np.load(P/'upper-bounds.npz');frac=data['fraction'];sel=np.argwhere(frac>0);rng=np.random.default_rng(11120261231);ixs=rng.choice(len(sel),128,replace=False);phaseDiff=[]
for at in ixs:
 j,i=sel[at];U,A,M,T=q.initial(j);c,I=A[i,1,:2];tau=m.TR+A[i,1,2]/(m.CP*(c+I));psat=np.exp(m.q70.log_sat(tau));P0=G*(c+I);pc0=P0*c/(c+g*I);assert pc0>psat
 def pc(settled,x):return (G*(c-x+I) if settled else P0)*(c-x)/(c-x+g*I)
 for mode,settled in [('settled',True),('suspended',False)]:
  mass=brentq(lambda x:pc(settled,x)-psat,0.,c,xtol=1e-11);diff=mass-data[mode][j,i];phaseDiff.append(abs(diff));checks+=test(1e-8,diff)
 checks+=test(1e-12,frac[j,i]-(1-psat/pc0))
out=dict(checks=checks,windowCases=len(cases),actualSuccessfulCases=sum(v['status']!='fail closed'for v in cases),max=worst,independentUpperRootCount=2*len(ixs),upperRootMassAgreementMax=max(phaseDiff),modelSha=q.sha(P/'model.py'),phaseVariantSha=q.sha(P/'latent-variant.py'),manifestSha=q.sha(P/'manifest.json'),boundsSha=q.sha(P/'bounds.json'))
(P/'qa.json').write_text(json.dumps(out,indent=2));print(out)
