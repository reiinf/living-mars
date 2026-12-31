"""Independent audit of exact actual prephase bank and matched phase-only subcycle control."""
import provider as V
import numpy as np,json,hashlib
P=V.P;K=V.K;m,z,*_=K.C.q101.inputs();A=m.area.astype(np.longdouble);r=json.load(open(P/'phase-control.json'));p=P/'phase-control.npz';assert hashlib.sha256(p.read_bytes()).hexdigest()==r['archiveSHA'];a=np.load(p);prior=json.load(open(P/'prior.json'));meta=prior['steps'][0]['sample'];assert meta['sha256']==r['actualSourceSHA'];f=np.load(P/meta['file']);e=np.load(P/'event-first.npz');checks=0
def eq(a,b,label,atol=0.,rtol=0.):
 global checks
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape;d=float(np.max(abs(a-b),initial=0));scale=max(1.,float(np.max(abs(b),initial=0)));assert d<=atol+rtol*scale,(label,d);checks+=max(1,a.size);return d
def h(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
for k,x in [('preMicroI','preI'),('preMicroN','preN'),('preMicroU','preU')]:assert h(a[x])==meta['omitted'][k]['sha256'];checks+=a[x].size
eq(a['frozen'],f['frozen'],'exact actual handoff');eq(a['frozen'],e['frozen'],'same actual event handoff')
q0=a['frozen'];I0=a['preI'];N0=a['preN'];U0=a['preU'];origin=N0.reshape(m.n,2,2,3).sum(axis=(1,3))+U0.sum(axis=(1,3))
results=[]
for name,qq,ii,nn,uu,rel,born in [('prior200',*[f[k]for k in ('q','I','N','U','phaseRelease','phaseBorn')]),('implicit50',*[a['implicit_'+k]for k in ('q','I','N','U','release','born')]),('event50',*[e[k]for k in ('q','I','N','U','phaseRelease','phaseBorn')])]:
 eq(qq[:,:,:6],q0[:,:,:6],'shared phase W/H unchanged');eq(qq[:,:,5]-qq[:,:,6],ii.sum(axis=2),'explicit phase mantle',atol=1e-14)
 o=nn.reshape(m.n,2,2,3).sum(axis=(1,3))+uu.sum(axis=(1,3));eq(o,origin,'actual local N by origin',atol=1e-8,rtol=2e-14);eq(nn,N0+born-rel,'actual active release/activation',atol=1e-8,rtol=2e-14)
 assert np.min(ii)>=0 and np.min(nn)>=0 and np.min(uu)>=0
 y=dict(mode=name,airIce=float(A@ii.sum(axis=(1,2)).astype(np.longdouble)),releasedN=float(A@rel.sum(axis=(1,2)).astype(np.longdouble)),releasedBins=int(np.count_nonzero(rel>0)));results.append(y)
 rr=next(x for x in r['cases']if x['mode']==name);eq(np.array(y['airIce']),np.array(rr['airIce']),'reported air ice exact');eq(np.array(y['releasedN']),np.array(rr['releasedN']),'reported returned count exact')
for prefix,ii in [('implicit_',a['implicit_I']),('phase',e['I'])]:
 g=a['implicit_phaseGrowGross'] if prefix=='implicit_' else e['phaseGrowGross'];s=a['implicit_phaseSublimGross'] if prefix=='implicit_' else e['phaseSublimGross'];eq(g-s,ii-I0,'gross phase changes vs exact prephase I',atol=2e-14)
res=dict(checks=checks,cases=results,subcyclingAirIceDelta=results[1]['airIce']-results[0]['airIce'],eventOnlyAirIceDelta=results[2]['airIce']-results[1]['airIce'])
(P/'verification-phase-control.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n');print('PASS phase control',res,flush=True)
