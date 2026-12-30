import model as m,numpy as np,json,hashlib,math
from pathlib import Path
P=m.P;R=json.loads((P/'results.json').read_text());ld=np.longdouble;sha=lambda b:hashlib.sha256(b).hexdigest();assert sha((P/'model.py').read_bytes())==R['modelSha']
for k,v in R['sourceSha'].items():assert sha((m.D/k).read_bytes())==v
mesh,z,dry,T,bank,support,ids=m.inputs();a=mesh.area[ids].astype(ld);rows=[];na=0
for c in R['cases']:
 f=P/c['archive']['name'];assert f.stat().st_size==c['archive']['size'] and f.stat().st_size<=800000 and sha(f.read_bytes())==c['archive']['sha256']
 with np.load(f,allow_pickle=False) as ff:assert set(ff.files)==set(c['spatial']);v={k:ff[k] for k in ff.files}
 for k,x in v.items():assert x.dtype.str=='<f8' and list(x.shape)==c['spatial'][k]['shape'] and sha(x.tobytes())==c['spatial'][k]['sha256']
 assert np.array_equal(ids,c['indices']) and np.array_equal(z[ids],v['z']) and np.array_equal(bank[ids],v['bank']) and np.array_equal(support[ids],v['support']);na+=len(v);x={k:q.astype(ld) for k,q in v.items()};Z=x['z'];g=ld(m.g);p=m.p
 # H+KE book and independent U/G pressure integral at actual overburden.
 def geom(q):
  a0=[m.col.geometry(w,p) for w in np.asarray(q,float)];T=np.array([v['T'] for v in a0],dtype=ld);s=q[:,:,0];D=s-q[:,:,5];V=q[:,:,6];pv=g*np.column_stack((s.sum(axis=1),s[:,1]));PV=(p.R*D+p.Rv*V)*T;scale=PV/(g*s);h=scale[:,0]*np.log(pv[:,0]/pv[:,1]);mean=np.column_stack((scale[:,0]*(1-pv[:,1]/(pv[:,0]-pv[:,1])*np.log(pv[:,0]/pv[:,1])),h+scale[:,1]));Gpot=g*s*(Z[:,None]+mean);U=q[:,:,4]-PV;E=U+Gpot;return E,h,T,pv
 E0,h0,T0,P0=geom(x['q0']);E,h,T1,P1=geom(x['q']);assert np.max(abs(h-x['Z']))<1e-7 and np.max(abs(h0-x['Z0']))<1e-7 and np.max(abs(T1-x['T']))<1e-9
 d0=x['q0'][:,:,0]-x['q0'][:,:,5];d=x['q'][:,:,0]-x['q'][:,:,5];W0=x['q0'][:,:,5].sum(axis=1)+x['s0'][:,0];W=x['q'][:,:,5].sum(axis=1)+x['s'][:,0];assert np.max(abs(W0-x['bank']))<1e-8
 G0=x['s0'][:,1]+x['s0'][:,2]+g*Z*x['s0'][:,0];G=x['s'][:,1]+x['s'][:,2]+g*Z*x['s'][:,0];net=x['ASR']-x['OLR'];scale=max(1.,abs(a@(E0.sum(axis=1)+G0)));masserr=float(np.max(abs(d.sum(axis=1)-d0.sum(axis=1))));werr=float(np.max(abs(W-W0)));glob=float(abs(a@(E.sum(axis=1)+G-E0.sum(axis=1)-G0-net))/scale)
 # Both pressure-interface work and mass-potential terms (same pair opposite signs), plus terrain change g z Δσ.
 w=x['vertWork']+x['vertPhi']+x['radWork']+x['radPhi']+x['groundWork']+x['groundPhi'];H=x['vertH']+x['layerHeat']+x['groundH'];ds=x['q'][:,:,0]-x['q0'][:,:,0];res=(E-E0)-H-np.column_stack((-w,w))-g*Z[:,None]*ds
 groundres=G-G0-x['surfaceHeat']-x['deepHeat']-x['groundThermal']-g*Z*(x['s'][:,0]-x['s0'][:,0]);fall=x['ice_fall']+x['liquid_fall'];grant=x['evaporated']-x['deposited']-x['ice_settled']-x['liquid_settled'];dsres=ds-np.column_stack((fall+grant,-fall));rad=x['layerHeat'].sum(axis=1)+x['surfaceHeat']+x['deepHeat']-net
 # Base saturation pressure at actual overburden; verify no supersaturation or unsupported frozen/liquid mixture.
 q=x['q'];I=q[:,:,5]-q[:,:,6]-q[:,:,7];V=q[:,:,6];L=q[:,:,7];pV=P1*p.Rv*V/(p.R*d+p.Rv*V);sat=np.empty_like(T1)
 for kind,mask in [('ice',T1<=m.th.TM),('liquid',T1>m.th.TM)]:
  if np.any(mask):sat[mask]=m.th.psat(np.asarray(T1[mask],float),kind)
 supersat=float(np.max(np.maximum(0,pV-sat)));condensed=(I+L)>1e-9;phaseErr=float(np.max(abs(pV[condensed]-sat[condensed]))) if np.any(condensed) else 0.
 assert max(masserr,werr)<1e-8 and glob<1e-10 and np.max(abs(res))<1e-3 and np.max(abs(groundres))<1e-3 and np.max(abs(dsres))<1e-8 and np.max(abs(rad))<1e-6 and supersat<1e-6 and phaseErr<1e-6 and np.min(I)>-1e-10 and np.count_nonzero(q[:,:,1:4])==0
 assert not np.any((I>1e-9)&(T1>m.th.TM+1e-8)) and not np.any((L>1e-9)&(T1<m.th.TM-1e-8))
 rows.append(dict(config=c['config'],dryKgM2=masserr,waterKgM2=werr,globalEnergyRel=glob,layerEnergyJm2=float(np.max(abs(res))),groundEnergyJm2=float(np.max(abs(groundres))),verticalMassKgM2=float(np.max(abs(dsres))),radiationPartitionJm2=float(np.max(abs(rad))),saturationViolationPa=supersat,condensedEquilibriumPa=phaseErr,upperIceKg=float(a@I[:,1]),upperPressurePaRange=[float(P1[:,1].min()),float(P1[:,1].max())]))
print(json.dumps(dict(arrays=na,sourceHashes=len(R['sourceSha']),cases=rows),indent=2,allow_nan=False))
