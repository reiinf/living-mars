"""Independent output audit of Q103: long-double physical balances and native Q13 Node optics.
No reuse of model.normalize or model.actual_run.
"""
import json, hashlib, subprocess, sys, importlib.util
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent;ROOT=P.parents[2];D=P.parent
J=json.loads((P/'results.json').read_text());S=json.loads((P/'snapshots.json').read_text());ld=np.longdouble
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
count=0;worst={}
def check(ok):
 global count
 count+=1
 if not np.all(ok):raise AssertionError(f'check {count}')
def err(key,a,b,tol,denom=1.):
 e=float(np.max(abs(np.asarray(a,ld)-np.asarray(b,ld))/np.maximum(np.asarray(denom,ld),1e-300)))
 worst[key]=max(worst.get(key,0.),e);check(e<tol)
def archive(o):
 f=P/o['name'];check(f.stat().st_size==o['bytes']<800000);check(sha(f)==o['sha256'])
 return np.load(f,allow_pickle=False)
for k,h in J['inputSha'].items():check(sha(ROOT/k)==h)
check(sha(P/'snapshots.json')==J['snapshotsSha']);check(sha(P/'model.py')==J['modelSha'])
G=archive(J['geometry']);A=G['area'].astype(ld);xyz=G['xyz'].astype(ld);hist=G['areaByHeight'].astype(ld);bins=G['heightBins'].astype(ld);g=ld('3.71');radius=ld('3396190')
# Independent native pixel area identity using cosine of cell centre, not edge differences.
i=np.arange(360,dtype=ld);pi=np.arccos(ld(-1));phi=pi/2-(i+.5)*pi/360
row=(2*pi/720)*radius**2*2*np.cos(phi)*np.sin(pi/720)
raw=np.frombuffer((ROOT/'assets/mola-height.bin').read_bytes(),dtype=np.uint8).reshape((360,720))
native=np.array([np.sum(row[:,None]*(raw==i),dtype=ld) for i in range(256)])
err('geometryBinArea',hist.sum(axis=0),native,6e-13,denom=np.maximum(1,native))
err('areaGlobal',A.sum(),4*pi*radius**2,1e-14,4*pi*radius**2)
keys=list(S['speciesMolarMass']);ms=np.array([ld(str(S['speciesMolarMass'][k]['molarMass']))/1000 for k in keys]);nodecases=[];nodewant=[]
for s,r in zip(S['snapshots'],J['inputs']):
 X=archive(r['archive']);T=ld(str(s['tempC']))+ld('273.15')
 kg=np.array([ld(str(s['drySpecies'][k]['kgM2'])) for k in keys]);n=kg/ms;x=n/n.sum();mm=kg.sum()/n.sum();Rd=ld('8.31446261815324')/mm;H=Rd*T/g
 w=np.exp(-bins/H);pref=ld(str(s['pressurePa']))*A.sum()/(native@w)
 sigma=(hist@w)*pref/A/g;eff=-H*np.log(g*sigma/pref)
 err('independentSigmaRel',X['sigma'],sigma,1e-12,sigma);err('effectiveHeight',X['zEff'],eff,1e-8)
 err('nativePref',r['referencePa'],pref,1e-13,pref)
 err('speciesClosed',A@X['speciesKgM2'].astype(ld),A.sum()*kg,1e-13,np.maximum(1,A.sum()*kg))
 err('pressureSpecies',X['pressurePa'],g*X['sigma'].astype(ld),1e-13,X['pressurePa'])
 err('moles',X['moleFraction'],x,1e-13)
 err('waterMean',s['wetMean'],sum(v['coverage'] for v in s['sites'])/3,1e-14)
 err('oxygenDisplay',s['oxygenPct'],100*x[keys.index('o2')],1e-13)
 p=g*sigma;pr=p/200*(x[0]+(1-x[0])*ld('.75'))/ld('.9875')
 err('pr',X['midpressureMbar'],pr,1e-12)
 check(np.all(X['gate']==((pr>=ld('.2'))&(pr<=200)&(T>=120)&(T<=320))))
 check(r['meshGateValid']==320 and r['nativeGateAreaFrac']>1-1e-13)
 err('LWclosure',X['surface']+X['air'],-X['OLR'],1e-10)
 for idx in [int(np.argmin(p)),int(np.argmax(p)),int(len(p)*.613)]:
    # independent actual original JS implementation on archived pressure, physically
    # identical conditional Ts=Tair, dry optics. No clipping flags allowed.
    nodecases.append(dict(Ts=float(T),Ta=[float(T)],p=float(p[idx]),pc=float(p[idx]*x[0]),mm=float(mm)))
    nodewant.append([float(X[k][idx]) for k in ['surface','air','OLR','down','up']])
source=(D/'Q-13/energy/non-gray.mjs').resolve().as_uri()
js="import {spectralLW} from "+json.dumps(source)+";const a=JSON.parse(process.argv[1]);console.log(JSON.stringify(a.map(d=>{let r=spectralLW(d.Ts,d.Ta,d.pc/100,{pressureMbar:d.p/100,weights:[1],meanMolarMass:d.mm,epsSurface:.96});return {v:[r.netLWsurface,r.netLWlayers[0],r.olr,r.downLW[0],r.upLW[0]],d:r.domain}})));"
jj=json.loads(subprocess.check_output(['node','--input-type=module','-e',js,json.dumps(nodecases)]))
check(all(not v['d']['pClamped'] and not v['d']['temperatureClamped'] for v in jj))
err('Q13NodeLW',np.array([v['v'] for v in jj]),np.array(nodewant),1e-8)
q59=np.load(D/'Q-59/terrain-320.npz');x=archive(J['inputs'][7]['archive'])
err('Q59AnchorSigma',x['sigma'],q59['dryMassKgM2'][1],1e-12,q59['dryMassKgM2'][1])
err('Q59MeanHeight',x['zMean'],q59['elevationMean'],1e-7)
# Independent physical reconstruction from archived q rather than re-running solver.
for run in J['runs']:
 X=archive(run['archive']);q0=X['initial'].astype(ld);q1=X['final'].astype(ld);z=X['z'].astype(ld)
 dr=lambda q: q[:,1:4]/q[:,0,None]
 v=dr(q1);T=(q1[:,4]/q1[:,0]-np.sum(v*v,axis=1)/2-g*z)/735
 err('dryVelocity',v,X['velocity'],1e-12);err('dryT',T,X['temperature'],1e-10)
 check(np.min(q1[:,0])>0 and np.min(T)>0)
 err('dryMass',A@q1[:,0],A@q0[:,0],1e-13,A@q0[:,0])
 err('dryEnergy',A@q1[:,4],A@q0[:,4]+run['heat_J'],1e-13,A@abs(q0[:,4]))
 omega=ld('7.088e-5')
 def axial(q):return omega*radius**2*(1-xyz[:,2]**2)*q[:,0]+radius*(xyz[:,0]*q[:,2]-xyz[:,1]*q[:,1])
 j0,j1=A@axial(q0),A@axial(q1)
 err('dryAxial',j1,j0+run['axial_terrain_Nms']+run['axial_drag_Nms'],1e-12,abs(j0))
 rms=np.sqrt(A@np.sum(v*v,axis=1)/A.sum());err('rms',run['windRMS'],rms,1e-12)
 check(run['stages']==2*run['steps'] and run['grossDonorFraction']<1 and run['maxSpeciesLedger']<1e-13)
 check(run['maxMassScatter']<1e-13 and run['maxEnergyScatter']<1e-13)
 if run['mode'] in ['effective','mean-matched']:check(run['windRMS']<1e-9 and run['maxDeltaT']<1e-9)
 elif run['mode']=='perturbed':check(run['windRMS']>0.005)
 elif run['mode']=='mean-mismatch':check(run['windRMS']>.1)
 elif run['mode']=='flat-mismatch':check(run['windRMS']>2)
# Actual Q89 strict guards tested separately; infer no unsupported table extension.
spec=importlib.util.spec_from_file_location('q103_guard_q89',D/'Q-89/model.py');q89=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q89;spec.loader.exec_module(q89)
bad=[(250,119.999,1e4,.9),(250,320.001,1e4,.9),(250,250,10.,.9),(250,250,50000.,.9),(250,250,1e4,1.01),(501,250,1e4,.9)]
for ts,ta,p,x in bad:
 try:q89.single_lw([ts],[ta],[p*x],[p])
 except ValueError:check(True)
 else:check(False)
out=dict(checks=count,maxResiduals=worst,Q13NodeCases=len(jj),strictRejected=len(bad),canonicalSnapshotCount=len(S['snapshots']),dryRunCount=len(J['runs']))
(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
