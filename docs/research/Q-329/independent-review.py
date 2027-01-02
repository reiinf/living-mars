#!/usr/bin/env python3
"""Independent Q329 checks: frozen stocks, energy with inverse Kepler phase and net transport.
Run python independent-review.py /path/to/repository. Reads only, no integration/network.
Uses scalar aggregation/analytic enthalpy in lieu of executing ledger.py or source functions.
"""
import argparse,numpy as np, math, hashlib, json
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__);p.add_argument('repository',type=Path);args=p.parse_args()
src=args.repository/'docs/research/Q-75'; out=Path(__file__).parent
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
for p,h in ((out/'PROTOCOL.md','b7ac42cd4fe960548fa418f8c1b03472dd49db91b2b15041ff29256b09d90800'),(src/'nominal-series-manifest.json','2c6cffd50c00ec0809b67087d864fd00bb053b6f5bd8a8abcd7e61b5acc6f6cc'),(src.parent/'Q-70/model.py','2f264af593515f032ede4b523634b086e473645cadb985f175f9efa3df52e3de'),(src/'model.py','d9c8844a5a6a751b35be29e1d9f913cffa760d8144dabff771744f533b55db9f'),(src.parent/'Q-11/energy/thermal.mjs','e765172ae02f35f82f4b57f9840f8e9aa23561ddbcb8c0939cc9484b1ad613ef')):
 assert sha(p)==h,(p,h)
manifest=json.loads((src/'nominal-series-manifest.json').read_text())
xs=[];ls=[];caps=[]
for ch in manifest['chunks']:
 p=src/ch['name'];assert sha(p)==ch['sha'];z=np.load(p,allow_pickle=False);xs.append(z['columns']);ls.append(z['Ls']);caps.append(z['capE15'])
Y=np.concatenate(xs);Ls=np.concatenate(ls);cap=np.concatenate(caps);assert hashlib.sha256(Y.tobytes()).hexdigest()==manifest['arrays']['columns']['sha'];assert hashlib.sha256(Ls.tobytes()).hexdigest()==manifest['arrays']['Ls']['sha']
c,i,m,T,Ta,p=(Y[:,1+36*k:1+36*(k+1)] for k in range(6))
assert Y.shape==(1374,327)
ws=[(math.sin(math.radians(j+5))-math.sin(math.radians(j)))/2 for j in range(-90,90,5)]
radius=3389500.;A=4*math.pi*radius**2;year=(686.98*86400);dt=year/1374;C=250*math.sqrt(year/math.pi)
# Invert the recorded Ls into the original Kepler mean phase (not evaluating the model orbit function).
def serial(L):
 v=math.radians((L-251)%360); e=2*math.atan2(math.sqrt(1-.0934)*math.sin(v/2),math.sqrt(1+.0934)*math.cos(v/2));M=e-.0934*math.sin(e)
 step=round((M/(2*math.pi)*1374)%1374);return step if step else 1374
nums=[serial(L)for L in Ls];assert set(nums)==set(range(1,1375))
bad=[k for k in range(len(nums)-1) if nums[k+1]-nums[k]!=1]
print('nonconsecutive sorted rows',[(Ls[k],Ls[k+1],nums[k],nums[k+1])for k in bad])
def L(T):
 # Algebraic rearrangement: RT T² d(log p_sat)/dT = RT[-TT f−T df/du].
 u=1-T/216.592; co=((1.,-14.740846),(1.9,2.4327015),(2.9,-5.3061778))
 F=math.fsum(a*u**j for j,a in co); d=math.fsum(a*j*u**(j-1)for j,a in co);return -(8.31446261815324/.0440095)*(216.592*F+T*d)
E=[]
for j in range(len(Ls)):
 vals=[]
 for k,w in enumerate(ws):
  ts,ta=float(T[j,k]),float(Ta[j,k]);ice=float(m[j,k]); g=float(c[j,k]);n=float(i[j,k]); et=C*(ts-150)+(g+n)*735*(ta-150)
  if ice:
   assert 85<=ts<=200
   et+=ice*(735*(ts-150)-L(ts))
  vals.append(w*et)
 E.append(math.fsum(vals))
Energy_res=[abs(E[j]-E[j-1]-(Y[j,-1]-Y[j,-2])*dt)for j in range(1,len(Ls)) if nums[j]-nums[j-1]==1]
print('maximum global residual J/m²',max(Energy_res));assert max(Energy_res)<1e-4
print('max p residual Pa',np.abs((c+i)*3.71-p).max(),'max global C residual kg/m²',max(abs(math.fsum(w*v for w,v in zip(ws,c[j]+m[j]))-2.83e16/A) for j in range(len(Ls))))
P=[0,30,60,90,120,135,145,160,166,185,210]
ids=[int(np.argmin(abs(Ls-x))) for x in P];assert all(x not in bad for x in range(ids[0],ids[-1]))
rad=lambda j,k:math.fsum(float(Y[h,-1]-Y[h,-2])*dt for h in range(j+1,k+1))
r=E[ids[-1]]-E[ids[0]]-rad(ids[0],ids[-1]);print('selected entire season residual J/m²',r);assert abs(r)<.02
def integral(v,ks):
 return math.fsum(float(v[k])*ws[k]*A for k in ks)
for ks,label in [(range(6,8),'50–60S'),(range(0,6),'60–90S'),(range(0,8),'50–90S')]:
 row=[]
 v=[integral(m[j],ks)for j in range(len(Ls))]
 zmax=max(v);jmax=v.index(zmax)
 for a,b,g,h in zip(P,P[1:],ids,ids[1:]):
  dm=integral(m[h]-m[g],ks);dc=integral(c[h]-c[g],ks);imp=integral(c[h]-c[g]+m[h]-m[g],ks)
  dep=math.fsum(max(0,float(m[j,k]-m[j-1,k]))*ws[k]*A for j in range(g+1,h+1) for k in ks)
  sub=math.fsum(max(0,float(m[j-1,k]-m[j,k]))*ws[k]*A for j in range(g+1,h+1) for k in ks)
  row.append([a,b,dm,dc,imp,dep,sub])
 print(label,'peak',Ls[jmax],zmax/1e15,'net ice; gas delta; import; depLower; subLower in 10^15 kg')
 for a,b,*vv in row: print(a,b,*[round(x/1e15,8) for x in vv])

for ks,label in [(range(6,8),'50–60S'),(range(0,6),'60–90S')]:
 v=[integral(m[j],ks)for j in range(len(Ls))]
 zmax=max(v);jmax=v.index(zmax);j0=ids[0]
 dm=integral(m[jmax]-m[j0],ks);dc=integral(c[jmax]-c[j0],ks);imp=integral(c[jmax]-c[j0]+m[jmax]-m[j0],ks)
 assert abs(dm+dc-imp)<100
 print(label,'start ice',v[j0]/1e15,'peak',Ls[jmax],dm/1e15,dc/1e15,imp/1e15,'import/net ice ratio %',100*imp/dm)
# The sign of positive import is poleward for these southern nested cap control volumes.
a=ids[P.index(145)];b=ids[P.index(160)];d=c[b]-c[a]+m[b]-m[a]
d50=integral(d,range(8));d60=integral(d,range(6));din=integral(d,range(6,8));dout=integral(d,range(8,36));print('145–160 boundaries',d50/1e15,d60/1e15,din/1e15,dout/1e15,'global residual kg',d50+dout,'internal residual kg',d50-d60-din)
assert d50<0<d60 and abs(d50-d60-din)<100 and abs(d50+dout)<A*1e-8
