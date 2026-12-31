"""Actual responsive native Q214 boundary at observed source geometry/controls."""
import model as x
import json,numpy as np
P=x.P;D=x.D
def main():
 refs,none,records,micros,scopes,hashes=x.e.chain();out=[]
 # Short full native coupled genesis rerun for two placements, inherited
 # .037 source conductivity endpoint vs archived .041. No new heat.
 for idx,name in [(0,'shallow'),(4,'deep')]:
  ix,st,src=x.e.opening(idx);src['k']=.037;dz=src['depth']/src['n'];src['connect']=src['fraction']/(.5*src['bottomDz']/src['lambdaSoil']+.5*dz/src['k']);src['internal']=src['fraction']*src['k']/dz
  ini=x.parts(st,ix,src);cum=0.;rows=[];t=0.;fail=None
  for j,(rec,micro)in enumerate(zip(records,micros)):
   if t>=x.SOL:break
   before=[a.copy()for a in st]
   try:*z,meta=x.e.step(st,src,ix,rec,micro)
   except ValueError as ex:assert all(np.array_equal(a,b)for a,b in zip(st,before));fail=str(ex);break
   st=z;t+=rec[0];cum+=meta['toa'];part=x.parts(st,ix,src);res=float(sum(part-ini)-cum);assert abs(res)<3e-5
   Ts=float(x.old.ground.surface_decode(st[1],x.p,x.CS,x.old.CD)[0][0]);Tp=float(x.old.phase(st[3],ix['V'])[0])
   stage=meta['stage'];rows.append([t,Ts,Tp,meta['toa'],float(stage['rad_ASR'][0]),float(stage['rad_OLR'][0]),float(stage['rad_sensible'][0]),float(stage['ext'][0]),float(meta['sourceFlux'][0]),float(meta['totals'][0]),*part,res])
  ar=np.array(rows);f=P/(name+'-native037.npz');np.savez_compressed(f,rows=ar,initial=ini,keys=np.array(['t','surfaceT','poreT','TOA','ASR','OLR','sensible','ext','sourceOut','poreHeat','source','dry','surface','pore','airNoKE','airKE','geo','res']))
  out.append(dict(name=name,accepted=t,steps=len(ar),failure=fail,maxSurface=float(max(ar[:,1])),maxPore=float(max(ar[:,2])),archive=f.name,sha=x.sha(f),k=.037,connect=src['connect'],internal=src['internal']))
  print(name,'responsive',len(ar),t,out[-1]['maxPore'],flush=True)
 json.dump(out,open(P/'native.json','w'),indent=2)
if __name__=='__main__':main()
