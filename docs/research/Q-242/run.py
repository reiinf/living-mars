import model as x
import json,numpy as np,math,hashlib
D=x.D;P=x.P
j=json.load(open(D/'Q-231/results.json'));k=json.load(open(D/'Q-237/results.json'))
s=next(a for a in j['runs']if a['case']=='warm-wide-proxy')
u=next(a for a in k['runs']if a['name']=='warm-lag')
v=next(a for a in k['runs']if a['name']=='warm-fast')
def tags(f,a):
 nt0=a['initialA']['d']/x.m.MD if 'initialA'in a else a['startA']['d']/x.m.MD
 nt1=(a['finalA']['d']if 'finalA'in a else a['endA']['d'])/x.m.MD
 N=.89*nt0
 if 'initialA'in a:
  # Q231 saved per-transport stage A dry, exact signed differences
  ar=np.load(f);idx=j['stateKeys'].index('d')
  A0=ar['A0'][idx];aa=np.column_stack([ar['advA'][:,idx],ar['diffA'][:,idx],ar['A'][:,idx]]).ravel()
  dd=-np.diff(np.r_[A0,aa])
 else:
  ar=np.load(f);dd=ar['flux'][:,k['fluxKeys'].index('dd')]
 out=sum(np.maximum(dd,0))/x.m.MD;inc=sum(np.maximum(-dd,0))/x.m.MD
 assert abs(nt1-(nt0-out+inc))<1e-12
 return dict(min=max(0.,N-out)/nt1,max=min(nt1,N+inc)/nt1,netN=N/nt1,grossOut=out,grossIn=inc)
t1=tags(D/'Q-231'/s['archive'],s);t2=tags(D/'Q-237'/u['archive'],u);t3=tags(D/'Q-237'/v['archive'],v)
scenes=[('Q218 actual opening',x.coldstock(),None,.89),('Q231 hot start',j['warm']['initialA'],j['warm']['initialB'],.89),
 ('Q231 wide start',s['initialA'],s['initialB'],.89)]
for name,a,b,t in [('Q231 wide end',s['finalA'],s['finalB'],t1),('Q237 lag end',u['endA'],u['endB'],t2),('Q237 fast end',v['endA'],v['endB'],t3)]:
 for edge in ['min','max']:
  scenes.append((name+' '+edge,a,b,t[edge]))
out=dict(iceBeta=x.BETAS,tagBounds={'Q231':t1,'Q237lag':t2,'Q237fast':t3},scenarios=[],note='stress only, no strict decode or transport evolution replacement')
for name,a,b,tag in scenes:
 for lawname,law in x.LAWS.items():
  for bn,beta in x.BETAS.items():
   try:z,st,en=x.invert(a,tag,law,beta)
   except ValueError as ex:
    out.setdefault('rejects',[]).append(dict(name=name,law=lawname,betaName=bn,tag=tag,reason=str(ex)));continue
   row=dict(name=name,law=lawname,betaName=bn,tag=tag,a=a,b=b,opening=st,complete=en,state=z,
     heatToOnset=st['U']-a['U'],heatToComplete=en['U']-a['U'],fullPhaseEnergy=en['U']-st['U'],
     remainingPhaseEnergy=max(0.,en['U']-max(st['U'],a['U'])))
   if b:
    E=a['U']+b['U'];Ustart=st['U']+x.receiver_energy(st['T'],b);Uend=en['U']+x.receiver_energy(en['T'],b)
    row.update(totalU=E,contactOnsetDeficit=Ustart-E,contactCompleteDeficit=Uend-E)
   if z:
    assert abs(z['U']-a['U'])<1e-6
   out['scenarios'].append(row)
 print(name,flush=True)
# Source prior parity, exact physical branch unchanged
out['strictDecoderUnchanged']=x.m.decode is x.x.strict_decode
json.dump(out,open(P/'results.json','w'),indent=1,allow_nan=False)
print('cases',len(out['scenarios']))
