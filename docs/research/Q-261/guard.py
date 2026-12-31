"""Independent summary of the conditional acoustic/continuum regime.
No pressure-wave or actual porous permeability inference.
"""
from run import *
def main():
 p=P/'results.json';r=json.loads(p.read_text());out=[];count=0
 for z in r['runs']:
  maxKn=maxMa=maxRe=maxHead=0.;minAc=math.inf;tau=[];vol=0.
  for pp in z['system']['paths']:
   T,P0=z['start']['T'],z['start']['P'];D12=k.d12(T,P0,z['system']['binary']);DK=(2/3)*pp['r']*math.sqrt(8*RV*T/math.pi);De=D12/(1+D12/DK) if z['system']['kn']else D12;tau.append(pp['L']**2/De);vol+=pp['L']*pp['A']
  for ff in z['files']:
   ar=np.load(P/ff['name'])
   for fx,paths,F in zip(ar['flux'],ar['path'],ar['F']):
    dt=fx[0];off=0
    for pp,rr in zip(z['system']['paths'],paths):
     n=pp['N'];zv,T,P0,c=rr[0],rr[8],rr[9],rr[10];Kn=9e-6*(T/200)*(600/P0)/pp['r'];speed=max(abs(zv),float(np.max(np.abs(F[off:off+n]))))/(dt*c*pp['A']);off+=n;Ma=speed/180;Re=c*MD*speed*2*pp['r']/m.mu_co2(T);head=8*m.mu_co2(T)*pp['L']*speed/(pp['r']**2*P0)if pp['L']>=20*pp['r']else 0.;ac=dt/(pp['L']/180);assert Kn<=.01 and Ma<=.1 and Re<=1000 and head<=.01 and ac>=5-1e-10;count+=1;maxKn=max(maxKn,Kn);maxMa=max(maxMa,Ma);maxRe=max(maxRe,Re);maxHead=max(maxHead,head);minAc=min(minAc,ac)
  out.append(dict(name=z['name'],maxKn=maxKn,maxMachConservative=maxMa,maxReConservative=maxRe,maxPoiseuilleHeadRatio=maxHead,minAcousticCrossings=minAc,tauDiffusion=tau,filmVolume=vol));print(z['name'],maxKn,maxMa,maxRe,maxHead,minAc)
 # Atomic unsupported controls: no accepted transaction, no stock change.
 z=next(x for x in r['runs']if x['name']=='warm-axial');src=json.loads((D/'Q-255/results.json').read_text());qz=next(x for x in src['runs']if x['name']=='reopen-axial');e=get(qz);sys,s=make(qz['startB'],qz['f0'],e,16);fail=[]
 try:step(sys,s,1e-5)
 except ValueError as ex:fail.append(dict(case='subacoustic interval',failure=str(ex)))
 else:raise AssertionError('subacoustic interval must fail')
 bad=s['nv'].copy();bad[0]=.5*s['c']*sys.volumes[0]
 try:thermo(sys,bad,s['frost'])
 except ValueError as ex:fail.append(dict(case='synthetic local x=0.5',failure=str(ex)))
 else:raise AssertionError('unsupported gas composition must fail')
 r['applicability']=dict(cases=out,pathSteps=count,atomicRefusals=fail);p.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
