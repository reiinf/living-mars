"""Actual opening root causality and packet-cap atomicity controls."""
import json,math
import numpy as np
import column as q

def main():
 out=[];checks=0
 for macro in (1,2):
  a,z,m,opts,f=q.init(macro,257);b=tuple(x.copy() for x in a);pack=np.array([[0,a[7][0,0],a[3][0,0,2]]]);p0=pack.copy();qold=q.CAP
  q.CAP=1;rejected=False
  try:q.settle(a,pack,z,m,.78125,opts,1)
  except AssertionError:rejected=True
  finally:q.CAP=qold
  assert rejected and np.array_equal(pack,p0) and all(np.array_equal(x,y) for x,y in zip(a,b));checks+=len(a)+2
  qq,C,s,N,Ng,V,vl,I,Sl=a;Rs,cp=opts['Rs'],opts['Cps'];qq,g=q.X.geom(qq,C,z,Rs,cp,V,vl,I);Pa=np.column_stack((g['Pb'],g['Pi']));sat=np.vectorize(q.K.saturation)(g['T'],Pa,g['r'],V+vl)
  # Prior scalar event on isolated resident lower bank WITHOUT any fall or
  # ground exchange. Its clock directly tests whether the actual starting
  # material has a short lifetime, not a reconstruction of actual movement.
  _,_,_,_,_,rows=q.old.E.micro_event(qq,C,V,vl,I,N,z,100.,Rs,cp,1.);row=rows[rows[:,1]==0][0];assert row[10]==1 and row[3]==0 and row[17]>0;checks+=3
  out.append(dict(macro=macro,atomicCapReject=rejected,temperatureK=g['T'][0].tolist(),pressurePa=Pa[0].tolist(),flatSaturation=sat[0].tolist(),radiiUm=[q.M.radius(I[0,j],N[0,j,2],q.RD)*1e6 for j in (0,1)],isolatedResidentLifeSeconds=float(row[17]),initialMantleKgM2=I[0].tolist(),initialMantledCountPerM2=N[0,:,2].tolist()))
 result=dict(status='PASS',checks=checks,cases=out);(q.P/'guards.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result,flush=True)
if __name__=='__main__':main()
