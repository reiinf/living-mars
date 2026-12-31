import model as x
import json,numpy as np,os
P=x.P
def main():
 allrows,hashes=x.frames();out={}
 hashes.extend(dict(Q=214,label=f'{lab}-{i:02}',sha=x.sha(x.D/'Q-214'/f'{lab}-{i:02}.npz')) for lab in ('shallow','middle')for i in range(4))
 for case,rows in allrows.items():
  f=P/(case+'-boundary.npz')
  if os.environ.get('Q260_AUDIT_REUSE')=='1' and f.exists():
   z=np.load(f);a=z['rows'];ini=z['initial'];assert len(a)==len(rows)
   err=float(max(abs(a[:,x.KEYS.index('TOA')]-np.array([r['toa']for r in rows]))));assert err<2e-6
  else:
   a,ini,err,*_=x.prep(case,None,{'deep':4,'none':4,'shallow':0,'middle':2}[case],rows)
   np.savez_compressed(f,rows=a,initial=ini,keys=np.array(x.KEYS))
  c={k:i for i,k in enumerate(x.KEYS)}
  sums={k:float(np.sum(a[:,c[k]],dtype=np.longdouble))for k in ('TOA','ASR','OLR','sensible','surfaceExt','groundH','groundW','soilFlux','poreHeat','sourceOut','radLower','radUpper','radGround','oldConductive')}
  end=a[-1,14:21];out[case]=dict(archive=f.name,sha=x.sha(f),steps=len(a),boundaryResidual=err,initial=ini.tolist(),end=end.tolist(),sums=sums,maxLedgerResidual=float(max(abs(a[:,c['res']]))))
  print(case,len(a),'actual boundary max residual',err,'TOA',sums['TOA'],flush=True)
 none=out['none'];matched={}
 for case,d in out.items():
  if case=='none':continue
  delta=np.array(d['end'])-np.array(d['initial'])-(np.array(none['end'])-np.array(none['initial']))
  src=d['sums']['sourceOut'];toa=d['sums']['TOA']-none['sums']['TOA'];assert abs(sum(delta)-toa)<1e-4
  matched[case]=dict(sourceOut=src,extraTOA=toa,extraASR=d['sums']['ASR']-none['sums']['ASR'],extraOLR=d['sums']['OLR']-none['sums']['OLR'],
   extraDry=delta[1],extraSurface=delta[2],extraPore=delta[3],extraAirNoKE=delta[4],extraAirKE=delta[5],extraGeo=delta[6],
   extraRetained=src+toa,partitionFraction=[-toa/src,*[float(z/src)for z in delta[1:]]],
   extraSurfaceExt=d['sums']['surfaceExt']-none['sums']['surfaceExt'],extraSensible=d['sums']['sensible']-none['sums']['sensible'],
   extraGroundH=d['sums']['groundH']-none['sums']['groundH'],extraSoilToSurface=-(d['sums']['soilFlux']-none['sums']['soilFlux']),
   residual=src+toa-float(sum(delta[1:])))
 json.dump(dict(keys=x.KEYS,parts=['source','dry','surface','pore','airNoKE','airKE','geo'],traces=out,matched=matched,sourceHashes=hashes),open(P/'audit.json','w'),indent=2)
if __name__=='__main__':main()
