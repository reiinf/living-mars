"""Independent archived-state reconstruction and replay of actual Q122/Q114."""
from model import *
checks=0;worst={}
def ck(k,a,b,atol=1e-8,rtol=0):
 global checks
 a,b=np.asarray(a),np.asarray(b);d=abs(a-b);tol=atol+rtol*np.maximum(abs(a),abs(b));n=np.broadcast(a,b).size
 if np.any(~np.isfinite(d))or np.any(d>tol):raise AssertionError((k,d.max(),np.max(d/np.maximum(tol,np.finfo(float).tiny))))
 checks+=n;worst[k]=max(worst.get(k,0.),float(d.max(initial=0.)))
def truth(k,v):
 global checks
 if not v:raise AssertionError(k)
 checks+=1

def independent_book(q,s,z,m,T,I,L,C,fp,omega,extraE,extraJ):
 """Independent geometric, thermal, rotating angular book, no model.book."""
 q,a=atm.geometry(q,z);sig=q[:,:,0];w=q[:,:,5];v=q[:,:,6];temp=a['T'];A=m.area.astype(np.longdouble);mass=sig.astype(np.longdouble);pw=w.astype(np.longdouble);rho=sig-w;pb=G*sig.sum(axis=1);pi=G*sig[:,1];h=(R*rho[:,0]+p.Rv*v[:,0])*temp[:,0]/(G*sig[:,0])*np.log(pb/pi)
 E=q[:,:,4]+G*z[:,None]*sig+np.column_stack((-pi*h,pi*h));airE=np.sum(A[:,None]*E.astype(np.longdouble),dtype=np.longdouble)
 bgE=A@(s[:,1]+s[:,2]+G*z*s[:,0]).astype(np.longdouble);mom=q[:,:,1:4].astype(np.longdouble);xyz=m.xyz.astype(np.longdouble);rp2=np.longdouble(m.radius)**2*np.sum(xyz[:,:2]**2,axis=1);Jrel=np.longdouble(m.radius)*np.cross(xyz[:,None,:],mom)[:,:,2];airJ=np.sum(A[:,None]*(Jrel+np.longdouble(omega)*rp2[:,None]*mass),dtype=np.longdouble);bgJ=A@(np.longdouble(omega)*rp2*s[:,0]+s[:,3]).astype(np.longdouble)
 # Fine actual MOLA centers and hydro PE; Q86 pure caloric tables.
 bb=fp['bounds'];n=fp['A'].shape[0];lat=np.radians(bb['north']-(np.arange(n)+.5)*(bb['north']-bb['south'])/n);r2=np.longdouble(m.radius)**2*np.cos(lat[:,None].astype(np.longdouble))**2;ww=(I+L).astype(np.longdouble)
 gE=np.sum((I*np.interp(T,q122.q86.q51.TICE,q122.q86.q51.HICE)+L*np.interp(T,q122.q86.q51.TLIQ,q122.q86.q51.HLIQ)+C*(T-q122.TM)+.5*G*L*L/(1000*fp['A'])+G*fp['z']*(I+L)).astype(np.longdouble))+extraE
 gJ=np.longdouble(omega)*np.sum(r2*ww,dtype=np.longdouble)+extraJ
 return np.array([np.sum(A[:,None]*(mass-pw),dtype=np.longdouble),np.sum(A[:,None]*pw,dtype=np.longdouble)+A@s[:,0].astype(np.longdouble)+ww.sum(dtype=np.longdouble),airE+bgE+gE,airJ+bgJ+gJ],np.longdouble)

def check_case(c):
 cfg=c['config'];dt=cfg['dt'];K=cfg['K'];k=cfg['k'];r=cfg['r'];omega=cfg['omega'];fall=cfg['fall'];settle=cfg['settle'];fp=q122.q116.footprint('valles');m=fp['m'];A=m.area;j=fp['parent'];bg=c['backgroundFraction'];ar0=np.load(P/c['archives'][0]['name']);source=D/'Q-116'/f"{c['case']}.npz";old=np.load(source,allow_pickle=False);truth('actual Q116 SHA',sha(source)==c['sourceSHA']);q0=ar0['contact_parent_q0'];bank=ar0['bank'];orig=ar0['bank0'];s0=ar0['s0'];u0=old['parent_q2'];
 ck('area complement',bg,1-fp['A'].sum()/A[j],1e-15);ck('single debit opening',float(np.longdouble(old['parentGroundBankRemaining'][j])-np.longdouble(bank[j])),c['openingUpperKg']+c['openingBulkKg']+c['openingVaporSeedKg'],.001);truth('unrelated banks identical',np.array_equal(bank[np.arange(len(A))!=j],old['parentGroundBankRemaining'][np.arange(len(A))!=j]));ck('opening upper W allocation',float((q0[j,1,5]-u0[j,1,5])*A[j]),c['openingUpperKg'],.001);ck('opening lower W allocation',float((q0[j,0,5]-u0[j,0,5])*A[j]),c['openingVaporSeedKg'],.001);ck('opening background W allocation',float(s0[j,0]*A[j]),c['openingBulkKg'],.001)
 ck('opening fine mass unchanged',ar0['contact_groundI0']+ar0['contact_groundL0'],old['I']+old['remainingSurfaceL'],1e-9);ck('background capacity scaled decode',q114.ground.surface_decode(s0[j:j+1],p,CS*bg,CD*bg)[0][0],c['openingBulkT'],1e-9)
 prev=None;extraE=extraJ=0.;terrain=0.;bo=None
 for n,aa in enumerate(c['archives']):
  file=P/aa['name'];truth('archive SHA',sha(file)==aa['sha256']);truth('archive compact',file.stat().st_size<800000);Z=np.load(file,allow_pickle=False);res=c['series'][n];rr=res['contact'];q,s,T,I,L,C,z=[Z[key]for key in ('contact_parent_q0','s0','contact_groundT0','contact_groundI0','contact_groundL0','contact_groundCapacity','contact_parent_z')];
  if prev is not None:
   for oldkey,new in [('q_final',q),('s1',s),('T1',T),('I1',I),('L1',L)]:ck('next state actual previous',prev[oldkey],new,1e-12)
  b0=independent_book(q,s,z,m,T,I,L,C,fp,omega,extraE,extraJ);bo=b0 if bo is None else bo
  ck('independent archived starting book',b0,Z['book0'],1e-8,3e-16)
  # Replay actual Q122 from exact state; also recover independent H terrain torque.
  qh,Tn,In,Ln,c0,a0=q122.step(q,z,m,fp,T,I,L,C,dt=dt,contact_on=rr['contact_on'],access=rr['access'],omega=omega)
  truth('actual Q122 qH bitwise',np.array_equal(qh,Z['q_h']));truth('actual Q122 regional exact',np.array_equal(Tn,Z['T1'])and np.array_equal(In,Z['I1'])and np.array_equal(Ln,Z['L1']));ck('actual contact mass',c0['netVaporKg'],rr['netVaporKg'],1e-12)
  qtest,h=q122.atm.step(Z['contact_parent_q1'],z,m,dt,omega);qtest,_=q122.atm.geometry(qtest,z);truth('one actual horizontal qH',np.array_equal(qtest,qh));ter=np.longdouble(dt)*np.sum(h['St'],dtype=np.longdouble);ck('independent terrain torque',ter,Z['terrain'][0],1.,1e-15);terrain+=ter
  if not rr['contact_on']:
   truth('closed regional and air identity',np.array_equal(Z['contact_parent_q0'],Z['contact_parent_q1'])and np.array_equal(T,Tn)and np.array_equal(I,In)and np.array_equal(L,Ln))
  if not rr['access']:ck('sealed fine W',rr['netVaporKg'],0.,0.)
  # Original moving actual Q114 vertical operators; no second horizontal.
  qm,lm,fm=q114.vertical_mix(qh,z,m,dt,K,omega,p);truth('actual Q114 mix bitwise',np.array_equal(qm,Z['q_mix']));qf,lf,ff=q114.vertical_fall(qm,z,m,dt,r,omega,fall,p);truth('actual Q114 fall bitwise',np.array_equal(qf,Z['q_fall']));ck('actual mix parcel',fm['mixPacket'],Z['mix_mixPacket'],0);ck('actual falling packet',ff['fallPacket'],Z['fall_fallPacket'],0)
  # Independent actual ground partition: compare other cells to original Q114;
  # parent original Q45 at complement area scaled k, capacities and fall fraction.
  qf,a=atm.geometry(qf,z);ids=np.flatnonzero(np.arange(m.n)!=j);ro,so,_,fo=q114.ground_exchange(qf[ids],s[ids],z[ids],subset(m,ids),dt,k,r,settle,omega,p);sig=qf[j,0,0];ice=atm.constituent(qf)[j,0,2];act=(atm.constituent(qf)[:,0,2]>0)&settle;raw,v,kn,re=q114.drag_rate(a,0,r,act);f=bg*(-np.expm1(-raw[j]*dt));newRate=-np.log1p(-f)/dt;pp=q114.col.q55.layer_params(qf[j],p)[0];rj,sj,fj=q114.ground.exchange(qf[j,:1],s[j:j+1],subset(m,[j]),pp,dt,CS*bg,CD*bg,k*bg,newRate)
  expected=qf.copy();ss=s.copy();expected[ids]=ro;expected[j,0]=rj[0];ss[ids]=so;ss[j]=sj[0];expected,_=atm.geometry(expected,z);ck('actual reassembled ground q',expected,Z['q_final'],1e-12);ck('actual reassembled ground s',ss,Z['s1'],1e-12)
  ck('actual complement ice',fj['ice_settled'][0]*A[j],ice*f*A[j],1e-6);ck('unrepresented fine fall fraction',res['ground']['potentialFineIceKg'],ice*(-np.expm1(-raw[j]*dt))*(1-bg)*A[j],1e-6)
  ck('parent actual vapor mass signed',fj['evaporated'][0]*A[j],res['parentGroundEvapKg'],1e-8);ck('parent actual deposition',fj['deposited'][0]*A[j],res['parentGroundDepKg'],1e-8);ck('parent ground momentum angular',float((sj[0,3]-s[j,3])*A[j]),res['parentGroundAngular'],1e-5)
  extraE+=rr['relativeKEtoGroundJ'];extraJ+=rr['angularGroundRelative'];ck('fine diss remap ledger',[extraE,extraJ],Z['regionExtraEJ'],1e-6)
  b1=independent_book(expected,ss,z,m,Tn,In,Ln,C,fp,omega,extraE,extraJ);ck('independent archived ending book',b1,Z['book1'],1e-8,3e-16);delta=b1-b0;delta[3]-=ter
  norm=np.array([max(1.,abs(b0[0])),max(1.,abs(b0[1])),max(1.,abs(b0[2])),max(1.,abs(b0[0])*m.radius*400.)],np.longdouble);rel=np.asarray(abs(delta)/norm,float);truth('independent conserved integrated book',max(rel)<2e-11);ck('relative conservation independent',rel,res['wholeRelative'],5e-16)
  # Actual next parent values from every stage; pressure shifts are demonstrably
  # recomputed and no previous atmosphere is restored before next contact.
  pseq=[];tseq=[];useq=[];piseq=[]
  for qu in [q,Z['contact_parent_q1'],qh,qm,qf,expected]:
   _,g=atm.geometry(qu,z);pseq.append(g['Pb'][j]);tseq.append(g['T'][j,0]);useq.append(g['u'][j,0]);piseq.append(g['Pi'][j]);
  ck('pressure actual each feedback stage',pseq,res['parentPb'],1e-11);ck('T actual each feedback stage',tseq,res['parentT'],1e-10);ck('velocity actual each feedback stage',useq,res['parentU'],1e-12);ck('Pi actual each feedback stage',piseq,res['parentPi'],1e-11)
  if c['label']=='dry':truth('dry no new water',np.all(expected[:,:,5]==0) and np.all(ss[:,0]==0));truth('dry Q114 local equals H only',np.array_equal(qh,expected))
  prev=Z
 # Single original bank, no double count including active solid, gas, bulk and
 # immutable pore/source stock. Longdouble to avoid hide packet-sized residual.
 opening=bank.astype(np.longdouble).sum()+bo[1]+np.longdouble(c['inactiveFinePoreSourceKg'])-orig.astype(np.longdouble).sum();closing=bank.astype(np.longdouble).sum()+b1[1]+np.longdouble(c['inactiveFinePoreSourceKg'])-orig.astype(np.longdouble).sum();ck('single initial global bank',opening,c['openingBankResidualKg'],1e-5);ck('single final global bank',closing,c['closingBankResidualKg'],1e-5);truth('closed inventory tiny bounded',abs(closing-opening)<1e-3)
 print('verified',c['label'],flush=True)

r=json.load(open(P/'results.json'));truth('model SHA',sha(P/'model.py')==r['modelSha']);
for src,h in r['inputs'].items():truth('source SHA',sha(D/src)==h)
for case in r['cases']:check_case(case)
cc={c['label']:c for c in r['cases']}
for prefix in ('warm','cold'):
 base=np.load(P/cc[prefix+'_strong']['archives'][0]['name']);
 for mode in ('weak','closed','sealed'):
  x=np.load(P/cc[prefix+'_'+mode]['archives'][0]['name']);truth('matched identical atmospheric opening',np.array_equal(x['contact_parent_q0'],base['contact_parent_q0']));truth('matched identical bulk opening',np.array_equal(x['s0'],base['s0']));truth('matched identical finite bank',np.array_equal(x['bank'],base['bank']))
 strong=sum(s['contact']['netVaporKg']for s in cc[prefix+'_strong']['series']);weak=sum(s['contact']['netVaporKg']for s in cc[prefix+'_weak']['series']);truth('more contact changes finite fine water',abs(strong)>abs(weak)>0);truth('closed fine zero',all(s['contact']['netVaporKg']==0 for s in cc[prefix+'_closed']['series']));truth('sealed fine zero mass',all(s['contact']['netVaporKg']==0 for s in cc[prefix+'_sealed']['series']))
# Distinct fail-closed actual lower condensate input, constructed using same
# conditioned bank as heldout. Also prove that background-only Q114 settling
# genuinely works for this supported isolated state; cannot feed it to Q122.
x=initialize('valles_cold',.006,190.,None,.003,.0015,188.,175.);q=x['q'].copy();s=x['s'].copy();m=x['m'];z=x['z'];j=x['fp']['parent'];_,a=atm.geometry(q,z);sig=q[j,0,0];W=q[j,0,5];d=sig-W;Tlow=180.;u=a['u'][j,0];f=q[j,:,0].sum()/sig;V=float(atm.th.th.sat_v(np.array([Tlow]),np.array([sig*f]),np.array([W*f]),p,'ice')[0]/f);q[j,0,6]=V;q[j,0,7]=0.;q[j,0,4]=CP*d*Tlow+V*atm.th.phase_enthalpy(Tlow,'vapour',p)+(W-V)*atm.th.phase_enthalpy(Tlow,'ice',p)+.5*sig*np.dot(u,u);q,_=atm.geometry(q,z)
try:q122.step(q,z,m,x['fp'],x['T'],x['I'],x['L'],x['C'],dt=17.)
except ValueError as e:guard=str(e);truth('actual mixed donor guard',guard=='contact donor mixed condensate unsupported')
else:raise AssertionError('unsupported lower cloud accepted')
q1,s1,flow,meta=actual_ground(q,s,z,m,17.,0.,3e-6,True,OMEGA,j,x['bg']);truth('actual background settles ice',meta['backgroundActualIceKg']>0);truth('nonzero potential unavailable fine fallout',meta['potentialFineIceKg']>0);ck('actual background expected ice',meta['backgroundActualIceKg'],meta['backgroundExpectedIceKg'],1e-6)
try:initialize(upper_fraction=.07,bulk_fraction=.04)
except ValueError:checks+=1
else:raise AssertionError('finite opening guard')
result=dict(checks=checks,replayedCases=len(r['cases']),replayedSteps=sum(c['config']['steps']for c in r['cases']),mixedDonorGuard=guard,actualBackgroundIceControl=meta,maxAbsolute=worst,modelSha=sha(P/'model.py'));(P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result)
