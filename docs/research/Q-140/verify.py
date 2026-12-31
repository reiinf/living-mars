"""Independent audit: immutable archive/source, Q80 replay, per-face scalar ledger.
No import of Q140 route or experiment."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,math
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q122=load('verify140q122','Q-122/model.py');q116=q122.q116;q80=q122.q86.q80;p=q80.q48.Friction();G=p.g;RHO=q80.RHO
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
count=0
def check(c):
 global count
 count+=np.size(c);assert np.all(c)
def near(a,b,rtol=0.,atol=0.):
 a,b=np.asarray(a),np.asarray(b);check(np.abs(a-b)<=atol+rtol*np.abs(b))
data=json.load(open(P/'results.json'));check(sha(P/'model.py')==data['modelSha']);rows={x['label']:x for x in data['cases']};metrics={}
for row in rows.values():
 label=row['label'];file=P/row['archive']['file'];check(file.stat().st_size==row['archive']['bytes']);check(file.stat().st_size<800000);check(sha(file)==row['archive']['sha256']);old=np.load(D/row['source'],allow_pickle=False);check(sha(D/row['source'])==row['sourceSha']);a=np.load(file,allow_pickle=False)
 is134=row['source'].startswith('Q-134')
 fp=q116.footprint('valles') if is134 else q116.footprint('hellas',shift=(2,-2));g=fp['g'];area=g.area;z=fp['z'].ravel();C=a['C'].ravel()
 check(a['A']==fp['A']);check(a['z']==fp['z']);check(fp['sha']==row['MOLA_SHA']);check(a['dx']==g.dx);check(a['dy']==g.dy)
 fields=('T1','I1','L1')if row['phase']=='post' else ('TContact','IContact','LContact')
 if not is134:fields=('Tf','I','remainingSurfaceL')
 for name,field in zip(('T','I','L'),fields):check(a['original'+name]==old[field])
 check(a['C']==old['contact_groundCapacity' if is134 else 'substrateC'])
 tagExpected=old['fine_fineDepositKg'] if is134 and row['phase']=='post' else np.zeros_like(a['A']);check(a['tag0']==tagExpected);near(row['tagInitialKg'],tagExpected.sum(),atol=1e-12)
 if is134 and row['phase']=='post':
  near((old['I1']+old['L1'])-(old['IContact']+old['LContact']),tagExpected,atol=2e-10)
  # Prior actual Q134 one-debit split. No extra from this route.
  case=next(c for c in json.load(open(D/'Q-134/results.json'))['cases']if row['source'].split('/')[-1].startswith(c['label']+'-step'));step=int(row['source'].split('-step')[-1].split('.')[0]);meta=case['series'][step]['ground'];near(float(tagExpected.sum())+meta['backgroundActualIceKg'],meta['fullParentIceDebitKg'],atol=1e-8)
 T,I,L=[a[k].ravel().copy()for k in ('T0','I0','L0')];W=I+L;tag=a['tag0'].ravel().copy();W0=W.copy();tag0=tag.copy();Cs=C;energy=lambda T,I,L:q122.solidH(T,I,L,C,area)
 E=energy(T,I,L);E0=E.copy();check(E==a['openingE'].ravel())
 if row['conditionedOpening']:
  near(W,(a['originalI']+a['originalL']).ravel(),atol=1e-10)
  origE=energy(a['originalT'].ravel(),a['originalI'].ravel(),a['originalL'].ravel())
  near(np.sum(E-origE,dtype=np.longdouble),0.,atol=1.)
  check(T[row['coldRecipient']]==260.)
 else:
  for k in ('T','I','L'):check(a[k+'0']==a['original'+k])
 # Actual, unchanged Q80 thermal route under explicit zero-source/zero-bank
 # dummy. No mass/heat transfer from dummy; both source ledgers constant.
 src=q80.q74.Ice(0,float(g.z[0]),float(area[0]),0.,1.,270.,1.)
 dur=row['dt']*row['routeSteps']
 if dur>0:
  actual=q80.ThermalRouting(g,src,a['T0'],a['C'],initial_ice=a['I0'],initial_liquid=a['L0']).simulate([],0.,duration_s=dur,thermal_dt_s=dur,route_dt_s=row['dt'],enabled=False,record=1)
  near(actual['liquid'],a['L1'],atol=1e-9);near(actual['ice'],a['I1'],atol=1e-9);near(actual['temperature'],a['T1'],atol=3e-11)
  final=actual['rows'][-1];check(final['source_debit_kg']==0.);check(final['source_credit_kg']==0.);check(final['heat_delivered_J']==0.);near(final['gross_face_water_kg'],row['grossKg'],atol=1e-9);near(final['face_dissipated_J'],row['faceDissJ'],atol=1e-8)
 else:
  check(a['T1']==a['T0']);check(a['I1']==a['I0']);check(a['L1']==a['L0'])
 # Independent scalar positive head and mass, exact stored actual debit,
 # phase root and book replay. Brackets from explicit laminar+rough formula.
 events=a['events'];bi=0;ei=0;Dsum=0.;gross=0.;tagGross=0.;tagBound=0.;boundTotal=0.;J=0.;F=0.;maxDepth=float((L/(RHO*area)).max());dz=[]
 rf2=a['rf2'].ravel();omega=row['omega'];dt=row['dt']
 for n in range(row['routeSteps']):
  for cid in (range(4) if n%2==0 else range(3,-1,-1)):
   sa,sb,dist,width=g.colors[cid];cap=[];sources=[];head=[]
   for i,j,d,w in zip(sa,sb,dist,width):
    h1=L[i]/(RHO*area[i]);h2=L[j]/(RHO*area[j]);dh=(z[i]-z[j])+h1-h2
    s,r,hs=(i,j,h1) if dh>=0 else (j,i,h2);D0=abs(dh);over=max(0.,hs-max(0.,z[r]-z[s]));aa=3*p.nu;bb=G*over**2*D0/d;cc=G*p.n**2*over**(2./3.)
    speed=2*bb/(aa+math.sqrt(aa**2+4*cc*bb));bound=min(dt*w*over*speed*RHO,L[s],RHO*D0/(1/area[s]+1/area[r]));cap.append(bound);sources.append(s);head.append((s,r,D0,over))
   boundTotal+=sum(cap);tagBound+=sum(v*tag[s]/W[s] if W[s]>0 else 0. for s,v in zip(sources,cap))
   near(a['bounds'][bi,:3],[n,cid,sum(cap)],rtol=5e-14,atol=1e-13)
   cg=0.
   while ei<len(events) and (events[ei,0],events[ei,1])==(n,cid):
    _,_,k,s,r,dm,td,diss,Hd,hs,hr,jj,fr=events[ei];k,s,r=int(k),int(s),int(r);S,R,D0,over=head[k];check((s,r)==(S,R));check(dm>0);check(dm<=cap[k]+1e-9);check(dm<=L[s]+1e-12);check(over>0);check(D0>0)
    # Exact Q80 transferred enthalpy/ME; own scalar replay.
    oldL=L.copy();ls,lr=L[s],L[r];ns,nr=ls-dm,lr+dm;sh=G*(ls**2-ns**2)/(2*RHO*area[s]);rh=G*(nr**2-lr**2)/(2*RHO*area[r]);ent=dm*float(np.interp(T[s],q80.q51.TLIQ,q80.q51.HLIQ))
    near([hs,hr,Hd,diss],[sh,rh,ent,G*(z[s]-z[r])*dm+sh-rh],rtol=5e-11,atol=1e-12)
    near(td,dm*tag[s]/W[s],rtol=1e-11,atol=1e-16);near(jj,omega*(rf2[s]-rf2[r])*dm,rtol=1e-11,atol=1e-12)
    tag[s]-=td;tag[r]+=td;W[s]-=dm;W[r]+=dm;E[s]-=ent+hs;E[r]+=ent+hr
    for idx in (s,r):T[idx],L[idx],_,_,_=q80.phase(float(W[idx]),float(E[idx]),float(C[idx]),float(area[idx]),G)
    near(fr,max(0.,nr-L[r]),atol=1e-9);Dsum+=diss;gross+=dm;cg+=dm;tagGross+=td;J+=jj;F+=fr;ei+=1;dz.append(z[s]-z[r])
   near(a['bounds'][bi,3],cg,atol=1e-12);bi+=1;maxDepth=max(maxDepth,float((L/(RHO*area)).max()))
 check(ei==len(events));check(bi==len(a['bounds']));near(T,a['T1'].ravel(),atol=3e-11);near(L,a['L1'].ravel(),atol=1e-9);near(W-L,a['I1'].ravel(),atol=1e-9);near(tag,a['tag1'].ravel(),atol=1e-10)
 near([gross,tagGross,Dsum,J,F,boundTotal,tagBound,maxDepth],[row[k]for k in ('grossKg','tagGrossKg','faceDissJ','groundAngularRemap','frozenReceivingKg','grossUpperBracketKg','tagUpperBracketKg','maxDepthM')],rtol=1e-10,atol=1e-11)
 near(W.sum(),W0.sum(),atol=1e-7);near(tag.sum(),tag0.sum(),atol=1e-9);check(tag>=-1e-9);check(tag<=W+1e-9);check(W>=0);check(L>=0);check(L<=W+1e-12)
 resE=np.sum((energy(T,W-L,L)-E0).astype(np.longdouble))+np.sum((G*z*(W-W0)).astype(np.longdouble))+Dsum;near(resE,0.,atol=2.)
 if 'contact' in row:
  # No fictitious evaporation sink: actual Q134 gas-only escrow and actual
  # horizontal state. Check local and global water delta directly.
  near(a['contact_groundI0'],a['I1'],atol=0.);near(a['contact_groundL0'],a['L1'],atol=0.)
  dm=a['contact_V']-a['contact_v0'];near(dm,a['contact_dm'],atol=1e-15)
  near(np.sum(a['I1']+a['L1']-a['contact_I']-a['contact_L']),dm.sum(),atol=1e-7)
  parentA=a['contact_parentArea'];q0=a['contact_parent_q0'];q2=a['contact_parent_q2'];dW=np.sum(parentA[:,None].astype(np.longdouble)*(q2[:,:,5]-q0[:,:,5]).astype(np.longdouble))
  near(dW,dm.sum(),atol=1e-5)
  check(a['bank']==old['bank']);check(a['bank0']==old['bank0']);near(row['contact']['netVaporKg'],dm.sum(),atol=1e-9)
  near(a['contact_residual'],row['contactWholeResidual'],atol=0.);check(np.abs(a['contact_residual'])<np.maximum(1.,np.abs(a['contact_book0']))*2e-10)
 metrics[label]=dict(transfers=len(events),minDropM=min(dz)if dz else None,maxDropM=max(dz)if dz else None,grossKg=gross,upperKg=boundTotal,tagKg=tagGross,phaseFreezeKg=F)
check(rows['warm2_post']['openingLiquidKg']==rows['warm2_post']['depositedPacketKg']);check(rows['warm2_pre']['openingLiquidKg']==0.);check(rows['warm2_post']['grossKg']==0.);check(rows['warm2_post']['grossUpperBracketKg']<1e-14);check(rows['warm2_post']['maxDepthM']<1e-10);check(rows['cold_actual']['openingLiquidKg']==0.);check(rows['cold_actual']['grossKg']==0.);check(rows['cold_no_settle']['depositedPacketKg']==0.);check(rows['cold_heldout']['grossKg']==0.);check(rows['warm_route_sealed']['grossKg']==0.);check(rows['hellas_heldout']['grossKg']>0.);check(rows['conditional_freeze']['frozenReceivingKg']>0.)
(P/'verification.json').write_text(json.dumps(dict(passed=True,checks=count,metrics=metrics),indent=2,allow_nan=False)+'\n');print('PASS',count)
