"""Independent scatter/replay of archived accepted common *mass* fluxes.
No reliance on model's flux or constituent update arithmetic.
"""
from pathlib import Path
import hashlib,json,math
import numpy as np
import model as m
P=Path(__file__).resolve().parent
N=0
def check(a,msg):
 global N;N+=1
 if not a:raise AssertionError(msg)
LD=np.longdouble
MM=np.array([44.0095,28.0134,39.948,31.9988,28.0101,40.],dtype=LD)*LD('.001');GG=LD('3.71');RG=LD('8.31446261815324')
def inventory(C,A):return np.sum(C*np.asarray(A,dtype=LD).reshape((len(A),)+(1,)*(C.ndim-1)),axis=0,dtype=LD)
def stage(C,s,F,h,A,E):
 # Independent positive donor-retention form: add only incoming material, subtract gross outgoing once per cell.
 # Construct physical edge transferred masses, not signed divergence.
 C=np.asarray(C,dtype=LD);s=np.asarray(s,dtype=LD);F=np.asarray(F,dtype=LD);A=np.asarray(A,dtype=LD);h=LD(h)
 each=C.reshape(len(C),-1,6);mass=s.reshape(len(C),-1);amount=F.reshape(len(E),-1)*h
 extensive=each*A[:,None,None];gross=np.zeros(mass.shape,dtype=LD);incoming=np.zeros_like(extensive);expected=np.zeros_like(mass)
 for e,(l,r) in enumerate(E):
  for k in range(mass.shape[1]):
   x=amount[e,k];don,rec=(l,r) if x>=0 else (r,l);x=abs(x)
   gross[don,k]+=x;incoming[rec,k]+=x*(extensive[don,k]/np.sum(extensive[don,k],dtype=LD));expected[rec,k]+=x
 retained=1-gross/(A[:,None]*mass);check(np.min(retained)>=0,'aggregate accepted donor bound');out=extensive*retained[...,None]+incoming
 # Denominator mass of parent vs constituent total can differ by roundoff. No post-correction.
 totalExpected=mass+(expected-gross)/A[:,None]
 return (out/A[:,None,None]).reshape(C.shape),totalExpected.reshape(s.shape),float(np.max(gross/(A[:,None]*mass))),float(np.max(abs(np.sum(out/A[:,None,None],axis=-1)-totalExpected)/totalExpected))

def check_case(c,f):
 C0,C,s0,sn,A,edges=[np.array(f[k],dtype=LD) for k in ('C0','C','sigma0','sigma','area','edges')];edges=edges.astype(int)
 F1=np.asarray(f['F1'],dtype=LD);isSS='F2' in f;F2=np.asarray(f['F2'],dtype=LD) if isSS else None;S1=np.asarray(f['stage1'],dtype=LD) if isSS else None;NS=np.asarray(f['sigmaSteps'],dtype=LD);dt=f['dt'];a,b=np.asarray(C0,dtype=LD),np.asarray(s0,dtype=LD);maxerr=0.;masserr=0.;donor=0.
 check(abs(sum(dt)-c['seconds'])<1e-10,'actual time stage duration');check(np.min(a)>=0 and np.all(a[...,5]==0),'canonical no other')
 for j,h in enumerate(dt):
  y,sy,D,k=stage(a,b,F1[j],h,A,edges);donor=max(donor,D);maxerr=max(maxerr,k)
  if isSS:
   masserr=max(masserr,float(np.max(abs(sy-S1[j])/S1[j])));check(masserr<1e-12,'first SSP stage parent mass')
   z,sz,D,k=stage(y,S1[j],F2[j],h,A,edges);donor=max(donor,D);maxerr=max(maxerr,k);a=.5*(a+z);expected=.5*(b+sz)
  else:a=y;expected=sy
  masserr=max(masserr,float(np.max(abs(expected-NS[j])/NS[j])));check(masserr<1e-12,'accepted parent mass on actual flux');b=NS[j]
  check(np.all(a>=0),'positive independent species');check(np.all(a[...,5]==0),'exact zero absent species');check(np.max(abs(a.sum(-1)-b)/b)<1e-12,'local independent closure')
 # Archive float rounding and alternate retention arithmetic, normalized by each local species or 1e-9 kg/m² for zero.
 endpoint=float(np.max(abs(a-C)/np.maximum(LD('1e-9'),np.maximum(a,C))));check(endpoint<1e-12,'independent *per species* endpoint');check(np.max(abs(C.sum(-1)-sn)/sn)<1e-12,'archive dry closure')
 x=C/MM;x/=x.sum(-1)[...,None];pressure=GG*sn if C.ndim==2 else np.column_stack((GG*sn.sum(1),GG*sn[:,1]));pp=pressure[...,None]*x;R=RG/(C.sum(-1)/(C/MM).sum(-1));ppErr=float(np.max(abs(pp-f['pp'])/np.maximum(LD('1e-15'),pp)));check(ppErr<1e-12 and np.max(abs(pp.sum(-1)-pressure)/pressure)<1e-12,'physical Dalton partial pressure');check(np.max(abs(R-f['Rdiag'])/R)<1e-12,'molar-weighted diagnostic R');check(np.max(abs(GG*C-f['weightPa'])/np.maximum(LD('1e-15'),GG*C))<1e-12,'partial vs column weight distinct')
 a0=inventory(C0,A);af=inventory(C,A);speciesRel=float(np.max(abs(af-a0)/np.maximum(1,a0)));check(speciesRel<1e-12,'independent species inventory per layer');s=next(x for x in m.snap if abs(x['age']-c['age'])<1e-12);canonical=np.array([s['drySpecies'][k]['kgM2'] for k in m.species],dtype=LD)*A.sum();total=a0.sum(0) if C.ndim==3 else a0;source=float(np.max(abs(total-canonical)/np.maximum(1,canonical)));check(source<1e-12,'canonical gas per species, no source');
 # Diagnostic global IX molecular partial pressure from canonical mass stocks; g*m_i is a weight equivalent, not true partial.
 n=canonical/MM;canonPP=LD(s['pressurePa'])*n/n.sum();actualPP=np.array([s['drySpecies'][k]['partialMbar']*100 for k in m.species],dtype=LD);check(np.max(abs(canonPP-actualPP)/np.maximum(LD('1e-12'),canonPP))<1e-12,'actual IX mass->partial');
 if c['mode']=='rest':check(c['windRMS']<1e-10,'balanced rest')
 if c['mode']!='moving_heterogeneous':check(np.max(abs(C/C.sum(-1)[...,None]-C0/C0.sum(-1)[...,None]))<1e-12,'homogeneous fractions exactly remain')
 else:check(c['oxygenMoleChangeMax']>1e-12,'nonzero oxygen transport')
 return dict(endpointRelative=endpoint,independentCommonMassRelative=masserr,independentSpeciesClosureRelative=maxerr,independentAggregateDonor=donor,independentSpeciesResidual=speciesRel,sourceCanonicalResidual=source,partialPressureRelative=ppErr)
def main():
 x=json.loads((P/'results.json').read_text());audit={}
 for c in x['cases']:
  path=P/c['archive']['name'];check(path.stat().st_size<800000 and hashlib.sha256(path.read_bytes()).hexdigest()==c['archive']['sha256'],'archive identity');
  with np.load(path,allow_pickle=False) as f:
   for k in f.files:check(np.all(np.isfinite(f[k])),'finite '+k)
   audit[c['name']]=check_case(c,f)
 for pre in ('one','two'):
  with np.load(P/f'{pre}_current_homo_move.npz') as h,np.load(P/f'{pre}_current_hetero_move.npz') as t:
   for k in ('initial','final','F1','sigmaSteps','dt'):check(np.array_equal(h[k],t[k]),'strict passive dry parity under composition contrast '+k)
   if 'F2' in h:check(np.array_equal(h['F2'],t['F2']),'same second SSP flux')
 # Heldout nondivisible steps, opposite direction, distinct actual IX ages, independent replay.
 a={}
 for i,func,seconds,U in [(6,m.q37case,217.,-8.5),(5,m.q84case,211.,-7.3)]:
  c,ar=func(i,'moving_heterogeneous',seconds,U=U,**({'step':71.} if func==m.q84case else {}));a[str(i)]={'case':c,'audit':check_case(c,ar)}
 # Finite simple edge test using actual mesh and a unit packet (not world gas).
 mesh,r,X,kg=m.source(8);s=X['sigma'];C=s[:,None]*X['massFraction'];F=np.zeros(len(mesh.l));target=s.copy();e=0;l,rr=mesh.l[e],mesh.r[e];F[e]=.25*s[l]*mesh.area[l];target[l]-=F[e]/mesh.area[l];target[rr]+=F[e]/mesh.area[rr];C2,Q,D=m.split_once(C,s,F,1.,mesh,target);check(np.allclose(C2[l],C[l]*.75,rtol=1e-12,atol=0),'finite 25% exact donor');check(np.allclose(C2[rr],C[rr]+C[l]*.25*mesh.area[l]/mesh.area[rr],rtol=1e-12,atol=0),'finite receiver asymmetry');
 # Positive noncanonical `other` as pure synthetic operator edge algebra: exchange a trace existing mass within cell, no world publication.
 Ctest=C.copy();Ctest[l,5]=Ctest[l,0]*.001;Ctest[l,0]-=Ctest[l,5];C3,Q,D=m.split_once(Ctest,s,F,1.,mesh,target);check(C3[rr,5]>0 and abs(float(inventory(C3,mesh.area)[5]/inventory(Ctest,mesh.area)[5]-1))<1e-12,'synthetic generic other tracer conserves')
 # Invalid donor stock and incompatible parent mass are rejected, not clamped.
 for args in [(C,s,F*8,1.,mesh,target),(C,s,F,1.,mesh,s),(C,s,F,-1.,mesh,target),(C.copy()-1,s,F,1.,mesh,target)]:
  try:m.split_once(*args)
  except ValueError:check(True,'invalid guard')
  else:raise AssertionError('guard failed')
 out=dict(checks=N,audit=audit,heldout=a,maximum={k:max(v[k] for v in audit.values()) for k in next(iter(audit.values()))},sourceSha={q.name:hashlib.sha256(q.read_bytes()).hexdigest() for q in (P/'model.py',P/'results.json',Path(__file__))});(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('checked',N,out['maximum'],flush=True)
if __name__=='__main__':main()
