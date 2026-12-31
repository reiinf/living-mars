"""Independent actual Q45 debit, Q80 fine phase and common atmospheric replay."""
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

def ibook(q,s,z,m,T,I,L,C,fp,omega,extraE,extraJ):
 q,a=atm.geometry(q,z);sig=q[:,:,0];w=q[:,:,5];v=q[:,:,6];temp=a['T'];A=m.area.astype(np.longdouble);mass=sig.astype(np.longdouble);pw=w.astype(np.longdouble);rho=sig-w;pb=G*sig.sum(axis=1);pi=G*sig[:,1];h=(R*rho[:,0]+p.Rv*v[:,0])*temp[:,0]/(G*sig[:,0])*np.log(pb/pi)
 E=q[:,:,4]+G*z[:,None]*sig+np.column_stack((-pi*h,pi*h));airE=np.sum(A[:,None]*E.astype(np.longdouble),dtype=np.longdouble);bgE=A@(s[:,1]+s[:,2]+G*z*s[:,0]).astype(np.longdouble)
 mom=q[:,:,1:4].astype(np.longdouble);xyz=m.xyz.astype(np.longdouble);rp2=np.longdouble(m.radius)**2*np.sum(xyz[:,:2]**2,axis=1);Jrel=np.longdouble(m.radius)*np.cross(xyz[:,None,:],mom)[:,:,2];airJ=np.sum(A[:,None]*(Jrel+np.longdouble(omega)*rp2[:,None]*mass),dtype=np.longdouble);bgJ=A@(np.longdouble(omega)*rp2*s[:,0]+s[:,3]).astype(np.longdouble)
 bb=fp['bounds'];n=fp['A'].shape[0];lat=np.radians(bb['north']-(np.arange(n)+.5)*(bb['north']-bb['south'])/n);r2=np.longdouble(m.radius)**2*np.cos(lat[:,None].astype(np.longdouble))**2;ww=(I+L).astype(np.longdouble)
 gE=np.sum((I*np.interp(T,q122.q86.q51.TICE,q122.q86.q51.HICE)+L*np.interp(T,q122.q86.q51.TLIQ,q122.q86.q51.HLIQ)+C*(T-q122.TM)+.5*G*L*L/(1000*fp['A'])+G*fp['z']*(I+L)).astype(np.longdouble))+extraE;gJ=np.longdouble(omega)*np.sum(r2*ww,dtype=np.longdouble)+extraJ
 return np.array([np.sum(A[:,None]*(mass-pw),dtype=np.longdouble),np.sum(A[:,None]*pw,dtype=np.longdouble)+A@s[:,0].astype(np.longdouble)+ww.sum(dtype=np.longdouble),airE+bgE+gE,airJ+bgJ+gJ],np.longdouble)

def check_case(c):
 cfg=c['config'];dt,K,k,r,omega=cfg['dt'],cfg['K'],cfg['k'],cfg['r'],cfg['omega'];fall,settle=cfg['fall'],cfg['settle'];fp=q122.q116.footprint('valles');m=fp['m'];j=fp['parent'];A=m.area;bg=c['backgroundFraction'];af=fp['A'];source=D/'Q-116'/f"{c['case']}.npz";truth('actual Q116 SHA',sha(source)==c['sourceSHA']);prev=None;extraE=extraJ=0.;bo=None
 for n,aa in enumerate(c['archives']):
  file=P/aa['name'];truth('archive SHA',sha(file)==aa['sha256']);truth('archive compact',file.stat().st_size<800000);Z=np.load(file,allow_pickle=False);res=c['series'][n];rr=res['contact'];meta=res['ground'];q,s,T,I,L,C,z=[Z[key]for key in ('contact_parent_q0','s0','contact_groundT0','contact_groundI0','contact_groundL0','contact_groundCapacity','contact_parent_z')];
  if prev is not None:
   for oldkey,new in [('q_final',q),('s1',s),('T1',T),('I1',I),('L1',L)]:ck('next exact state',prev[oldkey],new,1e-12)
  b0=ibook(q,s,z,m,T,I,L,C,fp,omega,extraE,extraJ);bo=b0 if bo is None else bo;ck('independent archived book0',b0,Z['book0'],1e-8,3e-16)
  # Independently derive gas parcel from actual vapour (not total W), finite
  # dry donor and full actual overburden; actual Q122 phase replay each cell.
  _,a=atm.geometry(q,z);D0=q[j,0,0]-q[j,0,5];V0=q[j,0,6];oldIce=q[j,0,5]-V0-q[j,0,7];Ta=a['T'][j,0];P0=a['Pb'][j];vol=af*.1;dry=vol*P0/(Ta*(R+p.Rv*V0/D0));vap=dry*V0/D0;ck('independent gas dry escrow',dry,Z['contact_Md'],1e-11);ck('independent only vapor escrow',vap,Z['contact_v0'],1e-11);truth('finite vapor donor',float(vap.sum())<=V0*A[j]+1e-8);ck('suspended initial',oldIce*A[j],rr['donorSuspendedIceKg'],1e-8);truth('no suspended debit before phase projection',abs(rr['preProjectionIceResidualKg'])<=rr['preProjectionIceULPboundKg']+1e-12)
  if rr['contact_on']:
   for i in np.ndindex(af.shape):
    p0=q122.contact(T[i],I[i],L[i],C[i],af[i],Ta,dry[i],vap[i],vol[i],P0,rr['access']);ck('actual regional Q122 contact T',p0['T'],Z['TContact'][i],1e-12);ck('actual contact pure phases',[p0['I'],p0['L'],p0['V']],[Z['IContact'][i],Z['LContact'][i],Z['contact_V'][i]],1e-12)
  else:truth('closed contact exact',np.array_equal(q,Z['contact_parent_q1'])and np.array_equal(T,Z['TContact'])and np.array_equal(I,Z['IContact'])and np.array_equal(L,Z['LContact']))
  # Original Q122 all-vapour comparator exact; prior mixed donor rejected.
  if abs(oldIce)<1e-14:
   qold,Told,Iold,Lold,ro,ao=q122.step(q,z,m,fp,T,I,L,C,dt=dt,contact_on=rr['contact_on'],access=rr['access'],omega=omega);truth('actual all-vapour Q122 H bitwise',np.array_equal(qold,Z['q_h']));truth('actual all-vapour fine bitwise',np.array_equal(Told,Z['TContact'])and np.array_equal(Iold,Z['IContact'])and np.array_equal(Lold,Z['LContact']))
  qh,h=gc.atm.step(Z['contact_parent_q1'],z,m,dt,omega);qh,_=gc.atm.geometry(qh,z);truth('actual Q108 H bitwise',np.array_equal(qh,Z['q_h']));ter=np.longdouble(dt)*np.sum(h['St'],dtype=np.longdouble);ck('actual terrain',ter,Z['terrain'][0],1.,1e-15)
  qm,lm,fm=q114.vertical_mix(qh,z,m,dt,K,omega,p);qf,lf,ff=q114.vertical_fall(qm,z,m,dt,r,omega,fall,p);truth('actual Q114 mix bitwise',np.array_equal(qm,Z['q_mix']));truth('actual Q114 fall bitwise',np.array_equal(qf,Z['q_fall']));ck('actual Q114 fall packet',ff['fallPacket'],Z['fall_fallPacket'],0)
  # Full original Q45 ice ledger, independently reassemble single parent debit.
  if meta['simultaneous']:
   qf,a=atm.geometry(qf,z);ice=atm.constituent(qf)[j,0,2];act=(atm.constituent(qf)[:,0,2]>0)&settle;raw,v,kn,re=q114.drag_rate(a,0,r,act);f=-np.expm1(-raw[j]*dt);pp=q114.col.q55.layer_params(qf[j],p)[0];rj,temp,fj=q114.ground.exchange(qf[j,:1],s[j:j+1],subset(m,[j]),pp,dt,CS*bg,CD*bg,0.,raw[j]);truth('one actual original Q45 full settle debit',np.array_equal(rj,Z['fine_parentRawSettledQ']))
   ck('actual total ice debit',float(fj['ice_settled'][0]*A[j]),meta['fullParentIceDebitKg'],1e-8);ck('from actual drag finite fraction',float(ice*f*A[j]),meta['fullParentIceDebitKg'],1e-8);dm=fj['ice_settled'][0]*af;dh=fj['condensate_energy'][0]*af;ck('fine area share',dm,Z['fine_fineDepositKg'],0);ck('fine donor H+KE exactly',dh,Z['fine_fineDonorHplusKEJ'],0);ck('fine actual stock',dm.sum(dtype=np.longdouble),meta['fineActualIceKg'],1e-9);ck('complement actual kg',fj['ice_settled'][0]*bg*A[j],meta['backgroundActualIceKg'],1e-8);ck('no double debit',dm.sum(dtype=np.longdouble)+meta['backgroundActualIceKg'],meta['fullParentIceDebitKg'],1e-8)
   Tc,Ic,Lc=Z['TContact'],Z['IContact'],Z['LContact'];zf=fp['z'];E0=Ic*np.interp(Tc,q122.q86.q51.TICE,q122.q86.q51.HICE)+Lc*np.interp(Tc,q122.q86.q51.TLIQ,q122.q86.q51.HLIQ)+C*(Tc-q122.TM)+.5*G*Lc*Lc/(1000*af);dE=dh+G*(z[j]-zf)*dm;ck('finite datum allocation',G*(z[j]-zf)*dm,Z['fine_fineDatumJ'],0);ck('finite thermal allocation',dE,Z['fine_fineDeltaThermalJ'],0)
   for i in np.ndindex(af.shape):
    W=Ic[i]+Lc[i]+dm[i];tn,ln,*_=q122.q86.q80.phase(float(W),float(E0[i]+dE[i]),float(C[i]),float(af[i]),G);ck('actual Q80 fine T',tn,Z['T1'][i],1e-11);ck('actual Q80 fine phases',[W-ln,ln],[Z['I1'][i],Z['L1'][i]],1e-9)
   # Independent angular and momentum packet from original donor point.
   ang=temp[0,3]-s[j,3];xyz=q122.fineXYZ(fp);rp2=m.radius**2*np.sum(m.xyz[j,:2]**2);rf2=m.radius**2*np.sum(xyz[...,:2]**2,axis=-1);dJ=ang*af+omega*(rp2-rf2)*dm
   ck('one actual fine remap J',dJ,Z['fine_fineExtraAngularJ'],1e-6);ck('actual fine absolute J',dJ+omega*rf2*dm,Z['fine_fineParentAbsoluteAngular'],1e-6);ck('fine remap sum',dJ.sum(dtype=np.longdouble),meta['fineRemapJ'],1e-6);mom=qf[j,0,1:4]-rj[0,1:4];ck('fine relative momentum actual packet',mom*af[...,None],Z['fine_fineRelativeMomentum'],0);ck('finite relative momentum split',Z['fine_fineRelativeMomentum'].sum(axis=(0,1))+mom*bg*A[j],mom*A[j],1e-8)
   sb=s[j:j+1].copy();sb[0,0]+=fj['ice_settled'][0]*bg;sb[0,1]+=fj['condensate_energy'][0]*bg;sb[0,3]+=ang*bg;truth('disjoint bg thermal/stock',np.array_equal(sb,Z['fine_parentBGSplit']));qa=qf.copy();qa[j,0]=rj[0];qa,_=atm.geometry(qa,z);pp2=q114.col.q55.layer_params(qa[j],p)[0];r2,s2,f2=q114.ground.exchange(qa[j,:1],sb,subset(m,[j]),pp2,dt,CS*bg,CD*bg,k*bg,0.);truth('actual bg vapor only (no second settle)',np.array_equal(r2,Z['fine_backgroundVapourOutQ'])and np.array_equal(s2,Z['fine_backgroundVapourOutS']))
   ids=np.flatnonzero(np.arange(m.n)!=j);ro,so,_,fo=q114.ground_exchange(qf[ids],s[ids],z[ids],subset(m,ids),dt,k,r,settle,omega,p);qo=qa.copy();ss=s.copy();qo[ids]=ro;qo[j,0]=r2[0];ss[ids]=so;ss[j]=s2[0];qo,_=atm.geometry(qo,z);truth('actual reassembled atmosphere q bitwise',np.array_equal(qo,Z['q_final']));truth('actual reassembled background s bitwise',np.array_equal(ss,Z['s1']))
  else:
   qo,ss,fo,mm=base.actual_ground(qf,s,z,m,dt,k,r,settle,omega,j,bg);truth('existing Q128 background operator exact',np.array_equal(qo,Z['q_final'])and np.array_equal(ss,Z['s1']));truth('fine no settle identity',np.array_equal(Z['TContact'],Z['T1'])and np.array_equal(Z['IContact'],Z['I1'])and np.array_equal(Z['LContact'],Z['L1']))
  extraE+=rr['relativeKEtoGroundJ'];extraJ+=rr['angularGroundRelative']+meta['fineRemapJ'];ck('fine angular and energy escrow',[extraE,extraJ],Z['regionExtraEJ'],1e-6)
  b1=ibook(Z['q_final'],Z['s1'],z,m,Z['T1'],Z['I1'],Z['L1'],C,fp,omega,extraE,extraJ);ck('independent archived book1',b1,Z['book1'],1e-8,3e-16);diff=b1-b0;diff[3]-=ter;norm=np.array([max(1.,abs(b0[0])),max(1.,abs(b0[1])),max(1.,abs(b0[2])),max(1.,abs(b0[0])*m.radius*400.)],np.longdouble);truth('whole closed ledger',max(abs(diff)/norm)<2e-11)
  prev=Z
 bk=Z['bank'].astype(np.longdouble).sum();orig=Z['bank0'].astype(np.longdouble).sum();inp=bk+bo[1]+np.longdouble(c['inactiveFinePoreSourceKg'])-orig;out=bk+b1[1]+np.longdouble(c['inactiveFinePoreSourceKg'])-orig;ck('one original bank opening',inp,c['openingBankResidualKg'],1e-5);ck('one original bank closing',out,c['closingBankResidualKg'],1e-5);truth('no additional stock',abs(out-inp)<1e-3)
 print('verified',c['label'],flush=True)

r=json.load(open(P/'results.json'));truth('model SHA',sha(P/'model.py')==r['modelSha']);truth('gas adapter SHA',sha(P/'gas_contact.py')==r['gasContactSha']);
for src,h in r['inputs'].items():truth('source SHA',sha(D/src)==h)
for case in r['cases']:check_case(case)
cc={c['label']:c for c in r['cases']}
for prefix in ('warm','cold'):
 c=cc['q128_'+prefix+'_closed'];old=next(x for x in json.load(open(D/'Q-128/results.json'))['cases']if x['label']==prefix+'_closed')
 for a,b in zip(c['archives'],old['archives']):
  x=np.load(P/a['name']);y=np.load(D/'Q-128'/b['name']);truth('existing Q128 closed complete atmosphere exact',np.array_equal(x['q_final'],y['q_final']));truth('existing Q128 closed complete ground exact',np.array_equal(x['s1'],y['s1']));truth('existing Q128 closed fine exact',np.array_equal(x['T1'],y['T1'])and np.array_equal(x['I1'],y['I1'])and np.array_equal(x['L1'],y['L1']))
# Independent original Q122 nonzero all-vapour contact (existing Q128 warm
# strong initial state); exact same original finite phase and H path.
old=next(x for x in json.load(open(D/'Q-128/results.json'))['cases']if x['label']=='warm_strong');z=np.load(D/'Q-128'/old['archives'][0]['name']);fp=q122.q116.footprint('valles');m=fp['m'];args=(z['contact_parent_q0'],z['contact_parent_z'],m,fp,z['contact_groundT0'],z['contact_groundI0'],z['contact_groundL0'],z['contact_groundCapacity']);a=q122.step(*args,dt=30.);b=gc.gas_step(*args,dt=30.);truth('actual Q122 open all-vapor nonzero exact',all(np.array_equal(a[i],b[i])for i in range(4)) and a[4]['netVaporKg']==b[4]['netVaporKg'])
# Isolated actual mixed donor: original Q122 explicitly rejects; new gas-only
# escrow conserves suspended ice before projection and supports same state.
x=initialize(seed_fraction=.006,Tg=190.,bulkT=175.,wind_ms=3.7,upper_fraction=.003,bulk_fraction=.0015,upperT=188.)
try:q122.step(x['q'],x['z'],x['m'],x['fp'],x['T'],x['I'],x['L'],x['C'],dt=17.)
except ValueError as e:truth('original mixed guard',str(e)=='contact donor mixed condensate unsupported')
else:raise AssertionError('original mixed unsupported donor')
# Isolated exact Q45 full debit in mixed lower without any fine vapor contact,
# actual Q128 background comparison and finite warm receiver melt.
a=ground_split(x['q'],x['s'],x['T'],x['I'],x['L'],x,17.,0.,3e-6,True,OMEGA,True);mm=a[-1];truth('isolated fine solid deposit',mm['fineActualIceKg']>0);truth('isolated cold receiver remains ice',np.all(a[4]==0));b=ground_split(x['q'],x['s'],x['T'],x['I'],x['L'],x,17.,0.,3e-6,True,OMEGA,False);ck('isolated Q128 missing share recovered',mm['fineActualIceKg'],b[-1]['potentialFineIceKg'],1e-9)
# Actual warm phase response to same incoming icy packet, no additional heat.
xw=initialize('valles_fine',seed_fraction=.006,bulkT=280.,wind_ms=3.7,upper_fraction=.003,bulk_fraction=.0015,upperT=188.);aw=ground_split(xw['q'],xw['s'],xw['T'],xw['I'],xw['L'],xw,17.,0.,3e-6,True,OMEGA,True);truth('isolated warm receiver melts deposited ice',np.all(aw[3]==0));ck('warm existing plus deposited water',float((aw[3]+aw[4]).sum()-(xw['I']+xw['L']).sum()),aw[-1]['fineActualIceKg'],1e-8)
# Synthetic guard only: high overburden supports a finite positive liquid
# fraction in lower layer. Not an IX or GRS scenario, never integrated.
q=x['q'].copy();j=x['fp']['parent'];q[j,1]*=5.;D0=q[j,0,0]-q[j,0,5];W=.019*D0;sig=D0+W;temp=274.;frac=(sig+q[j,1,0])/sig;v=float(atm.th.th.sat_v(np.array([temp]),np.array([sig*frac]),np.array([W*frac]),p,'liquid')[0]/frac);u=q[j,0,1:4]/q[j,0,0];q[j,0,0]=sig;q[j,0,1:4]=sig*u;q[j,0,5]=W;q[j,0,6]=v;q[j,0,7]=W-v;q[j,0,4]=CP*D0*temp+v*atm.th.phase_enthalpy(temp,'vapour',p)+(W-v)*atm.th.phase_enthalpy(temp,'liquid',p)+.5*sig*np.dot(u,u);q,_=atm.geometry(q,x['z']);truth('stable synthetic liquid guard state',q[j,0,7]>0)
try:gc.gas_step(q,x['z'],x['m'],x['fp'],x['T'],x['I'],x['L'],x['C'],dt=17.)
except ValueError as ex:truth('actual liquid donor rejected',str(ex)=='liquid donor unsupported')
else:raise AssertionError('actual liquid guard failed')
result=dict(checks=checks,replayedCases=len(r['cases']),replayedSteps=sum(c['config']['steps']for c in r['cases']),isolatedCold=mm,isolatedWarm=aw[-1],originalQ128ClosedParity=True,originalQ122OpenAllVaporParity=True,maxAbsolute=worst,modelSha=sha(P/'model.py'),gasContactSha=sha(P/'gas_contact.py'));(P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result)
