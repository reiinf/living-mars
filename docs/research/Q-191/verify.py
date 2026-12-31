from model import *
R=json.load(open(P/'results.json'));mesh,z,*_=C.q101.inputs();cell=284;xyz=mesh.xyz[cell];rad=mesh.radius;source=np.load(D/'Q-161/q126_sol_cooled_n02.npz');name='q126_sol_cooled_n02';counts={};checks=0;maxE=0.;maxW=0.;maxN=0.;maxAxial=0.;maxLabel=0.;maxOpt=0.
def ck(v,name):
 global checks
 if not np.all(v):raise AssertionError(name)
 checks+=np.size(v);counts[name]=counts.get(name,0)+np.size(v)
for path,h in R['sourceSHA'].items():ck(K.O.O.sha(D/path)==h,'pinned actual source')
for pck in R['packs']:
 ck(K.O.O.sha(P/pck['path'])==pck['sha'],'pack SHA');ck((P/pck['path']).stat().st_size==pck['bytes'],'pack bytes')
for c in R['cases']:
 pack=np.load(P/c['pack']);prefix=c['key']+'_';a={k[len(prefix):]:pack[k] for k in pack.files if k.startswith(prefix)};q,s,I,N,U,Ng,h,F,E,ll,ops,H,rec=[a[k] for k in ('q','s','I','N','U','Ng','hist','flow','events','lineage','lineageOps','heat','record')];nb=I.shape[-1]
 ck(q[0]==source[name+'_opening'],'same actual q');ck(s[0]==source[name+'_groundOpening'],'same actual surface');ck(abs(N[0].sum(axis=1)-source[name+'_NOpening'])<1e-7,'same finite N');ck(U[0]==source[name+'_UOpening'],'same unused')
 ck(abs(I.sum(axis=2)-(q[:,:,5]-q[:,:,6]-q[:,:,7]))<1e-12,'finite ice partition');ck((I>=0)&(N>=0),'nonnegative');ck((I<=0)|(N>0),'ice needs nuclei')
 book=np.array([Q.book(a,b,z[cell],xyz,rad) for a,b in zip(q,s)]);delta=book-book[0];delta[:,2]-=h[:,-1];maxE=max(maxE,float(abs(delta[:,2]).max()));maxW=max(maxW,float(abs(delta[:,1]).max()));ck(abs(delta[:,0])<1e-8,'dry ledger');ck(abs(delta[:,1])<1e-10,'water ledger');ck(abs(delta[:,2])<1e-4,'total energy ledger');maxAxial=max(maxAxial,float(abs(delta[:,3]).max()));ck(abs(delta[:,3])<.1,'axial ledger')
 count=N.sum(axis=(1,2))+U.sum(axis=1)+Ng.sum(axis=1);maxN=max(maxN,float(abs(count-count[0]).max()));ck(abs(count-count[0])<2e-5,'nuclei conservation')
 if c['reason']:ck(c['accepted']<200,'atomic accepted prefix')
 else:ck(c['accepted']==200,'full horizon')
 ck((ll[:,1]>=0)&(ll[:,1]<=ll[:,3]+1e-14)&(ll[:,3]<=ll[:,2]+1e-14)&(ll[:,2]<=s[:,0]+1e-12),'survival interval');ck(h[:,7]==0,'actual stable surface solid');ck((ops[:,1]<=0)&(ops[:,5]<=0),'actual net vapor loss each half')
 # Independent chronological bound update, not importing lineage functions.
 lower=upper=mix=arrivals=evap=0.
 for t,row in enumerate(F):
  ds=row[0];di=row[1:1+2*nb].reshape(2,nb);rel=row[1+2*nb:1+4*nb].reshape(2,nb);F1=row[1+4*nb:1+6*nb].reshape(2,nb);Fn1=row[1+6*nb:1+8*nb].reshape(2,nb);F2=row[1+8*nb:1+10*nb].reshape(2,nb);Fn2=row[1+10*nb:1+12*nb].reshape(2,nb);fall=F1+F2;fn=Fn1+Fn2
  want=I[t]+di-fall;want[0]+=fall[1];ck(abs(want-I[t+1])<1e-12,'bin ice ledger');ck(abs(Ng[t+1]-Ng[t]-fn[0])<1e-7,'ground packet N');ck(abs(s[t+1,0]-s[t,0]-fall[0].sum()-row[-4]-row[-2])<1e-10,'ground finite water')
  want=N[t]-rel-fn;want[0]+=fn[1];ck(abs(want-N[t+1])<1e-6,'bin active N ledger');ck(abs(U[t+1]-U[t]-rel.sum(axis=1))<1e-6,'unused release ledger')
  ck((E[t]<0)|(E[t]<=ds+1e-10),'event time bracket');ck((E[t]>=0)==(rel>0),'events release counted N')
  s0,x1,f1,f2,s1,x2=ops[t];ck(abs(s0-s[t,0])<1e-12 and abs(s1-s0-x1-f1-f2)<1e-12,'chronological finite water');ck(abs(f1-F1[0].sum())<1e-14 and abs(f2-F2[0].sum())<1e-14,'lineage exact ground arrival');ck(abs(x1-row[-4])<1e-14 and abs(x2-row[-2])<1e-14,'lineage exact Q45 vapor')
  for water,x,add in [(s0,x1,f1+f2),(s1,x2,0.)]:
   if x<0:
    ev=-x;evap+=ev;lower=max(0.,lower-ev);upper=min(upper,max(0.,water-ev));mix*=max(0.,1-ev/water) if water>0 else 0
   arrivals+=add;lower+=add;upper+=add;mix+=add
  er=float(np.max(abs(ll[t+1]-[arrivals,lower,upper,mix,evap])));maxLabel=max(maxLabel,er);ck(er<1e-13,'independent lineage replay')
  r=B.radius(I[t+1],N[t+1]);m=Q.geometry(q[t+1])
  for j,k in zip(*np.where(I[t+1]>0)):
   d=L.drag(float(m['T'][j]),float(m['P'][j]),float(r[j,k]));ck(d['Re']<45 and d['Mach']<.1,'Q179 all endpoints')
  dsumm=a['dragSummary'][t];ck(dsumm[1]<45 and dsumm[3]<45,'actual half fall Re')
 for j in range(len(H)):
  f=a['flux'][j];M=a['M'][j];per=a['per'][j];pi=a['preHeatI'][j];pn=a['preHeatN'][j];pre=a['preHeatQ'][j];S=a['forcing'][j,0];heat=H[j]
  ck(abs(per.sum(axis=1)-M)<1e-12,'all optical bins sum');ck(np.all(per[pi>0][:,:,0]>0),'all positive optical bins');ck(abs(f[:4].sum())<1e-8 and abs(f[4:].sum()-S)<1e-8,'SW/LW book');ck(abs(heat[:4].sum()-heat[-2])<1e-8,'external heat')
  if c['mode']=='held':
   prior=np.load(D/'Q-179'/('heat_q126_sol_cooled_n02_'+('1' if c['var']==.1 else '2')+'.npz'))
   for k in ('heat','M','per','flux','forcing','preHeatQ','preHeatS','preHeatI','preHeatN'):ck(np.array_equal(a[k][j],prior[k][j]),'actual archival source')
  else:
   ix=np.where(abs(h[:,0]-j*c['macro'])<1e-9)[0][0];ck(pre==q[ix],'refreshed actual macro q');ck(a['preHeatS'][j]==s[ix],'refreshed actual macro surface');ck(pi==I[ix],'refreshed actual macro I');ck(pn==N[ix],'refreshed actual macro N')
   # one exact largest optical recomputation per case validates actual all-bin calculations.
   if j==len(H)-1:
    r=B.radius(pi,pn);m=Q.geometry(pre);l,k=np.unravel_index(np.argmax(np.where(pi>0,r,0)),r.shape);expect=K.O.allmom(float(m['T'][l]),float(r[l,k]*1e6))*pn[l,k]*math.pi*r[l,k]**2;opt=np.max(abs(expect-per[l,k]));maxOpt=max(maxOpt,float(opt));ck(opt<1e-12,'exact large-tail source')
A=json.load(open(P/'event-audit.json'))
for a in A:
 ck(a['rows'][0]['error']<4e-5 and a['rows'][-1]['error']<4e-5,'independent radius event roots')
out=dict(checks=int(checks),categories=counts,maxEnergy=maxE,maxWater=maxW,maxN=maxN,maxAxial=maxAxial,maxOptical=maxOpt,maxLineage=maxLabel,status='PASS')
(P/'verification.json').write_text(json.dumps(out,indent=2));print(out)
