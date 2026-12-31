"""Independent audit of archived state/phase/flux identities, not re-running advance."""
from model import *
C=0
def check(v):
 global C;C+=np.size(v)
 if not np.all(v):raise AssertionError(('check',C,np.asarray(v).shape))
def close(a,b,rtol=1e-10,atol=1e-10):check(np.isclose(a,b,rtol=rtol,atol=atol))
r=json.load(open(P/'results.json'));check(r['modelSHA']==sha(P/'model.py'));check(r['q20SHA']==sha(D/'Q-20/model/chamber-results.json'))
R0=p.R;R1=p.Rv
for c in r['cases']:
 x=c['opening'];file=D/'Q-170'/f"{c['source']}.npz";check(sha(file)==x['archiveSHA']);old=np.load(file);i=c['cell'];j=c['stage'];prefix=f'stage{j}_'
 close(x['oldW'],old['poreW'][i,0]);close(x['oldH'],old[prefix+'poreH1'][i,0]);close(x['Tp'],old[prefix+'poreT'][i,0]);close(x['V'],old['poreCapacityVolume'][i,0]);close(x['K'],0 if c['dry'] else old['poreConductance'][i,0]);close(x['soil'],old[prefix+'postPoreS'][i]);close(x['fraction'],old['poreCapacityVolume'][i,0]/(.5*old['poreOverlap'][i,0]))
 check(sha(P/(c['label']+'.npz'))==c['archiveSHA']);a=np.load(P/(c['label']+'.npz'));Y,F,Z=[a[k]for k in ('Y','F','Z')];close(Y[0],x['state']);check(len(Y)==len(F)+1)
 close(c['seconds'],len(F)*c['dt']);check(np.isfinite(Y));check(Y[:,[0,1,3,4]]>=0)
 debit=np.array(x['gasDebit']);row=np.array(x['qRow']);rem=np.array(x['qRemain']);close(row-rem,np.r_[debit[:2].sum(),debit[:2].sum()*row[1:4]/row[0],debit[2],debit[1],debit[1],0],atol=1e-6);close(debit[0],Y[0,0]+Y[0,3]);close(debit[1],Y[0,1]+Y[0,4]-x['W'])
 # Full original condensed energy retained as active + fixed original gauge.
 origI=0 if c['dry'] else float(old[prefix+'poreI'][i,0]);origL=0 if c['dry'] else float(old[prefix+'poreL'][i,0]);T=x['Tp']
 e0=sum(m*(float(g.hs(T,k,p))-PR/rho) for m,k,rho in [(origI,'ice',RI),(origL,'liquid',RL)] if m)
 close(e0+x['fixedGauge'],x['oldH']);close(Y[0,2]+Y[0,5]+x['fixedHtoU']-e0,debit[2]);close(Y[:,0]+Y[:,3],Y[0,0]+Y[0,3]);close(Y[:,1]+Y[:,4],Y[0,1]+Y[0,4]);close(Y[:,2]+Y[:,5]+Y[:,6],Y[0,2]+Y[0,5]+Y[0,6])
 for ix in np.unique(np.r_[np.arange(0,len(Y),max(1,len(Y)//40)),len(Y)-1]):
  s,z=Y[ix],Z[ix]
  for ind,offset,V in [(0,0,x['V']),(3,7,x['Va'])]:
   T,v,I,L,void,pd,pv=z[offset:offset+7];d,w,E=s[ind:ind+3]
   close(v+I+L,w);close(void,V-I/RI-L/RL);close(pd*void,d*R0*T);close(pv*void,v*R1*T);check(pd>0 and pv>=0 and pv/(pd+pv)<=.02)
   new=d*(p.cp-R0)*T+v*(float(g.hv(T,p))-R1*T)
   if I:new+=I*(float(g.hs(T,'ice',p))-PR/RI)
   if L:new+=L*(float(g.hs(T,'liquid',p))-PR/RL)
   close(new,E,rtol=2e-10,atol=1e-5);check(v<=w+1e-12)
   sat=float(g.psat(T));check(pv<=sat+1e-6)
   if I+L>1e-12:close(pv,sat,rtol=2e-8,atol=1e-7)
  ss=np.array(x['soil']);ss[1]=s[6];close(z[-1],g.surface_decode(ss[None,:],p,q.CS,q.CD)[0][0])
 if len(F):
  heat,dm,md,ev,ed,Dcoef,dx,pp,pa,donP,donA=F.T
  close(np.diff(Y,axis=0),np.column_stack([md,-dm,heat-ev+ed,-md,dm,ev-ed,-heat]),atol=2e-9)
  close(md,dm*R1/R0);close(heat,x['K']*c['dt']*(Z[:-1,-1]-Z[:-1,0]));check(dm<=donP+1e-12);check(-dm<=donA+1e-12);check(dm*dx>=0)
  close(c['netWaterOut'],dm.sum());close(c['grossWaterOut'],np.maximum(dm,0).sum());close(c['grossWaterIn'],-np.minimum(dm,0).sum())
  if c['law']=='sealed':check(np.all(F[:,1:6]==0))
  else:check(abs(pp-pa)/np.maximum(pp,pa)<=.1);check(np.min(pp)>5899)
 if c['law']=='measured':check(c['seconds']==0 and 'beyond measured' in c['error'])
 print(c['label'],len(F),c['error'])
# Explicit actual warm saturation domain counterexample from measured ancestor.
try:
 x=opening('fast_day',0,0);solve(x['state'],x)
except ValueError as er:
 check('dilute' in str(er));warm=str(er)
else:raise AssertionError('warm dilute counterexample not rejected')
(P/'verification.json').write_text(json.dumps(dict(assertions=C,pass_=True,warmRejection=warm),indent=2)+'\n');print('PASS',C)
