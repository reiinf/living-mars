"""Reproduce the exact Q141 rejected inputs and diagnose the inherited contact boundary."""
from pathlib import Path
import sys,json,numpy as np,math
from scipy.optimize import brentq
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-135'))
import model as x
q=x.q129;contact=q.contact;ph=q.q;ad=q.x
r=json.loads((P/'north-index.json').read_text());last=r['chunks'][-1];assert r['status']=='fail closed';a=np.load(P/last['file'],allow_pickle=False);origin=a['states'][-1].copy();rows=[];arrays={'origin':origin};diagnoses=[]
for ix,fail in enumerate(last['trialFailures']):
 t,ii,h,err=fail;assert t==r['elapsed'];trace=[]
 def capture(A,U,M,enabled=True):
  trace.append(q.pack(A,U,M))
  return contact(A,U,M,enabled)
 q.contact=capture
 try:
  x.step(*q.unpack(origin),h,q.SOL[ii],strict=True);raise AssertionError('missing blocker')
 except ValueError as ex:assert str(ex)==err
 finally:q.contact=contact
 assert len(trace) in (1,2,3,4);stage='C'+str(len(trace));state=trace[-1];A,U,M=q.unpack(state);band=2;b=A[band];z=ph.geom(b);D=ad.contrast(b);B,info=ad.adjust(b,U[band],M[band],q.C[band]);assert np.array_equal(b,B)and info['status']=='fail closed';arrays[f'trace{ix}']=np.array(trace);arrays[f'contact{ix}']=b;arrays[f'ground{ix}']=np.array([U[band],M[band],q.C[band]])
 rhoR=ph.R*z['n']/z['mass'];Tl,Tu=z['t'];cap=z['mass'].prod()/z['mass'].sum();pk=b*(cap/z['mass'])[:,None];d=pk[::-1]-pk
 def td(a):
  B=b+a*d
  try:g=ph.geom(B);return dict(fraction=a,temperature=g['t'].tolist(),contrast=ad.contrast(B),deltaS=ad.entropy_air(B)-ad.entropy_air(b),supported=True)
  except ValueError as e:return dict(fraction=a,supported=False,error=str(e))
 # Resolve thermodynamic support and contrast at much smaller scales, no accept.
 probes=[td(i)for i in [0.,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3,1e-2,1./64]]
 def capCross(theta,j):
  bb=b+theta*d
  return bb[j,3]-ph.H(200.,bb[j,0]+bb[j,1],bb[j,2])
 boundary=None
 for j in range(2):
  if b[j,2]>0 and capCross(0,j)<=0 and capCross(1/64,j)>0:
   amax=brentq(lambda a:capCross(a,j),0,1/64,xtol=1e-15);boundary=dict(layer=j,fraction=amax,probe=td(amax*(1-1e-10)))
 # Exact heat-only supported upper bound, neutral unlike equal T if it exists.
 hb=min(ph.H(Tl,z['gas'][0],b[0,2])-ph.H(max(Tu,85. if b[0,2]>0 else 80.),z['gas'][0],b[0,2]),ph.H(min(Tl,200. if b[1,2]>0 else 400.),z['gas'][1],b[1,2])-ph.H(Tu,z['gas'][1],b[1,2]))
 def heat(a):
  B=b.copy();B[:,3]+=np.array([-a,a]);zz=ph.geom(B);return B,ad.contrast(B),zz
 hp=None
 if hb>0:
  try:B0,dd,zz=heat(hb*(1-1e-10));hp=dict(Qbound=hb,Tend=zz['t'].tolist(),contrast=dd)
  except ValueError as e:hp=dict(Qbound=hb,error=str(e))
  if hp.get('contrast',1)<0:
   root=brentq(lambda a:heat(a)[1],0,hb*(1-1e-10),xtol=1e-10);bb,dd,zz=heat(root);book,S=ph.check(bb,U[band],M[band],b,U[band],M[band],q.C[band]);hp.update(diagnosticNeutralQ=root,diagnosticNeutralContrast=dd,diagnosticEntropy=S,diagnosticT=zz['t'].tolist(),diagnosticBook=book.tolist() if hasattr(book,'tolist') else book)
 dr=dict(step=h,time=t,forcingIndex=ii,forcingLs=float(q.END[ii]),stage=stage,band=band,latitude=float(q.lat[band]),reason=err,A=b.tolist(),T=z['t'].tolist(),groundT=float(ph.soil(U[band],M[band],q.C[band])),P=z['p'].tolist(),scale=z['scale'].tolist(),rhoR=rhoR.tolist(),z=float(z['z']),densityContrast=float(D),ice=b[:,2].tolist(),packetProbes=probes,packetBoundary=boundary,heatProbe=hp)
 rows.append(dr);print(dr,flush=True)
np.savez_compressed(P/'blocker.npz',**arrays);(P/'blocker.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
