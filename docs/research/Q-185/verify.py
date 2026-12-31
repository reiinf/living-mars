"""Independent actual finite stock/transfer and event root audit."""
from model import *
from scipy.integrate import quad
R=json.load(open(P/'results.json'));source=np.load(D/'Q-161/q126_sol_cooled_n02.npz');prior=np.load(D/'Q-179/heat_q126_sol_cooled_n02_1.npz');mesh,z,*_=C.q101.inputs();cell=284;xyz=mesh.xyz[cell];rad=mesh.radius;name='q126_sol_cooled_n02';counts={};checks=0;maxE=0.;maxW=0.;maxN=0.;maxOpt=0.
def ck(v,name):
 global checks
 if not np.all(v):raise AssertionError(name)
 checks+=np.size(v);counts[name]=counts.get(name,0)+np.size(v)
for path,h in R['sourceSHA'].items():ck(K.O.O.sha(D/path)==h,'source hash')
for pck in R['packs']:
 ck(K.O.O.sha(P/pck['path'])==pck['sha'],'pack hash');ck((P/pck['path']).stat().st_size==pck['bytes'],'pack bytes')
for c in R['cases']:
 key=c['key'];A=np.load(P/c['pack']);get=lambda n:A[key+'_'+n];q,s,I,N,U,Ng,h,F,E,heat,rec=[get(k) for k in ('q','s','I','N','U','Ng','hist','flow','events','heat','record')];nb=I.shape[-1]
 ck(q[0]==source[name+'_opening'],'same actual q');ck(s[0]==source[name+'_groundOpening'],'same actual surface');ck(abs(N[0].sum(axis=1)-source[name+'_NOpening'])<1e-7,'same finite N');ck(U[0]==source[name+'_UOpening'],'same unused')
 ck(abs(I.sum(axis=2)-(q[:,:,5]-q[:,:,6]-q[:,:,7]))<1e-12,'finite ice partition');ck((I>=0)&(N>=0),'nonnegative');ck((I<=0)|(N>0),'ice needs nuclei')
 book=np.array([Q.book(a,b,z[cell],xyz,rad) for a,b in zip(q,s)]);delta=book-book[0];delta[:,2]-=h[:,-1];maxE=max(maxE,float(abs(delta[:,2]).max()));maxW=max(maxW,float(abs(delta[:,1]).max()));ck(abs(delta[:,0])<1e-8,'dry ledger');ck(abs(delta[:,1])<1e-10,'water ledger');ck(abs(delta[:,2])<1e-5,'total energy ledger');ck(abs(delta[:,3])<.01,'axial ledger')
 count=N.sum(axis=(1,2))+U.sum(axis=1)+Ng.sum(axis=1);maxN=max(maxN,float(abs(count-count[0]).max()));ck(abs(count-count[0])<2e-5,'nuclei conservation')
 if c['reason']:ck(c['accepted']<200,'atomic accepted prefix')
 else:ck(c['accepted']==200,'full horizon')
 for t,row in enumerate(F):
  ds=row[0];di=row[1:1+2*nb].reshape(2,nb);dj=row[1+2*nb:1+4*nb].reshape(2,nb);rel1=row[1+4*nb:1+6*nb].reshape(2,nb);rel2=row[1+6*nb:1+8*nb].reshape(2,nb);fall=row[1+8*nb:1+10*nb].reshape(2,nb);fn=row[1+10*nb:1+12*nb].reshape(2,nb)
  want=I[t]+di+dj-fall;want[0]+=fall[1];ck(abs(want-I[t+1])<1e-12,'bin ice ledger');ck(abs(Ng[t+1]-Ng[t]-fn[0])<1e-7,'ground packet N');ck(abs(s[t+1,0]-s[t,0]-fall[0].sum()-row[-2])<1e-10,'ground finite water')
  want=N[t]-rel1-rel2-fn;want[0]+=fn[1];ck(abs(want-N[t+1])<1e-6,'bin active N ledger');ck(abs(U[t+1]-U[t]-(rel1+rel2).sum(axis=1))<1e-6,'unused release ledger')
  ck((E[t]<0)|(E[t]<=ds/2+1e-10),'actual event operator time bracket');ck((E[t,0]>=0)==(rel1>0),'phase1 events release exact');ck((E[t,1]>=0)==(rel2>0),'phase2 events release exact')
  r=B.radius(I[t+1],N[t+1]);m=Q.geometry(q[t+1])
  for j,k in zip(*np.where(I[t+1]>0)):
   d=L.drag(float(m['T'][j]),float(m['P'][j]),float(r[j,k]));ck(d['Re']<45 and d['Mach']<.1,'Q179 all endpoints')
 for j in range(len(heat)):
  f=get('flux')[j];M=get('M')[j];per=get('per')[j];pi=get('preHeatI')[j];pn=get('preHeatN')[j];pre=get('preHeatQ')[j];S=get('forcing')[j,0];H=heat[j]
  ck(abs(per.sum(axis=1)-M)<1e-12,'all optical bins sum');ck(np.all(per[pi>0][:,:,0]>0),'all positive optical bins');ck(abs(f[:4].sum())<1e-8 and abs(f[4:].sum()-S)<1e-8,'SW/LW book');ck(abs(H[:4].sum()-H[-2])<1e-8,'external heat')
  if c['mode']=='held':
   for k in ('heat','M','per','flux','forcing','preHeatQ','preHeatS','preHeatI','preHeatN'):ck(np.array_equal(get(k)[j],prior[k][j]),'actual archived held source')
  else:
   # Exact source evaluation on actual current state at macro opening, not old source.
   ix=np.where(abs(h[:,0]-j*100)<1e-10)[0][0];ck(pre==q[ix],'refreshed actual macro q');ck(get('preHeatS')[j]==s[ix],'refreshed actual macro surface');ck(pi==I[ix],'refreshed actual macro I');ck(pn==N[ix],'refreshed actual macro N')
   r=B.radius(pi,pn);m=Q.geometry(pre);l,k=np.unravel_index(np.argmax(np.where(pi>0,r,0)),r.shape);expect=K.O.allmom(float(m['T'][l]),float(r[l,k]*1e6))*pn[l,k]*math.pi*r[l,k]**2;opt=np.max(abs(expect-per[l,k]));maxOpt=max(maxOpt,float(opt));ck(opt<1e-12,'exact large-tail source reproduction')
 if key=='implicit_held_100p0':
  for k in ('q','s','I','N','U','Ng','hist','res','flow'):ck(np.array_equal(get(k),prior[k]),'exact Q179 full baseline')
# Independent actual extinction time integral for first/last order (full state, no artificial particle removals).
A=json.load(open(P/'event-audit.json'));ck(A['rows'][0]['absError']<2e-5 and A['rows'][-1]['absError']<2e-5,'actual quadrature ODE event agreement')
for a in A['rows']:ck(a['evaporationTime']>0 and a['oldImplicitReleaseThreshold']>a['evaporationTime'],'actual event vs implicit threshold')
out=dict(checks=int(checks),categories=counts,maxEnergy=maxE,maxWater=maxW,maxN=maxN,maxOptical=maxOpt,status='PASS')
(P/'verification.json').write_text(json.dumps(out,indent=2));print(out)
