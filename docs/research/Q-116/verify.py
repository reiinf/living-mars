"""Independent exact geographic area/parent, finite pressure/energy and face flux audit."""
from model import *
count=0;worst={}
def ck(x):
 global count
 assert x;count+=1
def close(a,b,t,name,rel=0.):
 x=abs(float(a)-float(b));worst[name]=max(worst.get(name,0.),x);assert x<=t+rel*abs(float(b)),(name,a,b,x,t);ck(True)
def total(v):return float(np.sum(np.asarray(v,np.longdouble),dtype=np.longdouble))
D0=json.loads((P/'results.json').read_text());manifest=json.loads((REPO/'assets/regional-atlas/manifest.json').read_text())
for p,h in D0['inputs'].items():ck(sha(D/p)==h)
for name,r in D0['cases'].items():
 p=P/r['archive']['file'];ck(sha(p)==r['archive']['sha']);ck(p.stat().st_size==r['archive']['bytes']);ck(p.stat().st_size<800000)
 with np.load(p)as f:
  for k,meta in r['archive']['fields'].items():ck(list(f[k].shape)==meta['shape']);ck(hashlib.sha256(f[k].astype('<f8').tobytes()).hexdigest()==meta['sha']);ck(np.all(np.isfinite(f[k])))
  # Native MOLA input exact rectangle, not scaled local IX mass. Independent
  # geometry center formula reconstructs each original native footprint cell.
  site=next(x for x in manifest['sites']if x['id']==r['site']);fp=REPO/'assets/regional-atlas'/f"{r['site']}-mola.bin";ck(sha(fp)==r['MOLA_SHA']);z0=np.fromfile(fp,'<i2').reshape(512,512);yy,xx=254+r['shift'][0],254+r['shift'][1];ck(np.array_equal(z0[yy:yy+4,xx:xx+4],f['zfine']))
  b=r['bounds'];lat=np.linspace(b['north'],b['south'],4,endpoint=False)-(b['north']-b['south'])/8.;dphi=math.radians((b['north']-b['south'])/4.);dl=math.radians((b['east']-b['west'])/4.);R0=q110.R;af=2*R0**2*dl*math.sin(dphi/2)*np.cos(np.deg2rad(lat))
  for ij in np.ndindex(4,4):close(f['Afine'][ij],af[ij[0]],2e-6,'true spherical fine area',rel=2e-12)
  s=4//r['group'];g=r['group'];area=f['Afine'].reshape(s,g,s,g).sum(axis=(1,3));zz=(f['Afine']*f['zfine']).reshape(s,g,s,g).sum(axis=(1,3))/area;ck(np.array_equal(area,f['A']));ck(np.array_equal(zz,f['z']));close(total(area),r['footprintAreaM2'],1e-8,'matched footprint')
  # Heldout full brute actual face normal check of boundary and interior;
  # candidate parent not nearest center. Coordinates must stay native GRS pixel.
  me,m=q110.mesh(r['n']);j=r['parent'];V=q110.q53.inward(m);rng=np.random.default_rng(116+len(name));ll=np.column_stack((rng.uniform(b['south'],b['north'],100),rng.uniform(b['west'],b['east'],100)));ll=np.deg2rad(ll);pts=np.column_stack((np.cos(ll[:,0])*np.cos(ll[:,1]),np.cos(ll[:,0])*np.sin(ll[:,1]),np.sin(ll[:,0])))
  for pt in pts:
   ids=np.flatnonzero((V@pt>=0.).all(axis=1));ck(len(ids)==1 and ids[0]==j)
  ck(r['parentInclusionMargin']>r['parentEdgeAngularStep']);close(r['parentAreaM2'],m.area[j],.1,'true parent area')
  # Independent single-lineage initial stock and source split (no new water,
  # no duplicated Q56/Q65 bank). Fine shares from parent entire cell density.
  stock=me['coefficient']*1600*.5*r['frac']*me['area'];ck(np.array_equal(stock,f['parentGroundBankInitial']));expected=f['A']*stock[j]/m.area[j]*r['active_fraction'];close(total(expected),r['singleDebitedPacketKg'],1e-8,'single water debit');ck(np.allclose(expected,f['initialActive'],rtol=1e-15,atol=1e-12));ck(np.array_equal(f['initialActive']-f['sourceAllocation'],f['initialFine']));close(total(f['sourceAllocation']),r['sourceInitialKg'],1e-9,'source same stock');ck(np.count_nonzero(stock-f['parentGroundBankRemaining'])==int(r['singleDebitedPacketKg']>0));close((stock[j]-f['parentGroundBankRemaining'][j])-r['singleDebitedPacketKg'],0.,max(np.spacing(stock[j]),1e-10),'remaining bank rounding')
  I,L,V,LP,EP,T=f['I'],f['L'],f['V'],f['pore'],f['poreEnergy'],f['Tf'];A=f['A'];Z=f['z'];C=f['substrateC'];Md=f['escrowDry'];Vg=f['contactGasVolume'];T0=r['T'];si=r['sourceStateInitial'];sf=r['sourceStateFinal'];
  ck(np.all((I>=0)&(L>=0)&(V>=0)&(LP>=0)&(LP<=L)));close(total(C)+r['sourceSubstrateCapacityJK'],total(f['fullSubstrateCapacity']),.01,'one substrate capacity ledger');close(total(I+L+V)+sf['water_kg'],r['singleDebitedPacketKg'],1e-8,'fine closed stock');close(total(I+f['remainingSurfaceL']+LP)+sf['water_kg'],r['groundWKg'],1e-8,'retained stock');close(total(V),r['exportedVaporKg'],1e-8,'exported water');close(r['sourceInitialKg']-r['sourceDebitKg'],r['sourceFinalKg'],1e-8,'finite source heat release');close(total(f['parentGroundReturnedPhaseMass']),r['groundWKg'],1e-8,'parent phase bookkeeping')
  close(total(f['parentGroundReturnedPhaseMass'][j]),total(I+L)+sf['water_kg'],1e-8,'parent ground returned mass');ck(not np.any(f['parentGroundReturnedPhaseMass'][np.arange(r['n'])!=j]))
  # True bounded one-cell pore debit audit, removing its hydrostatic-depth
  # energy only once and retaining same bed gravitational datum.
  pe=.5*G*(L**2-(L-LP)**2)/(1000.*A);close(total(pe),total(f['sinkPE']),1e-8,'sink hydro debit');hliq=np.interp(T,q86.q51.TLIQ,q86.q51.HLIQ);close(total(LP*hliq+G*Z*LP+pe),total(EP),1e-4,'retained pore energy')
  if r['percolation']:
   cap=.02*f['initialActive'];kin=A*.001*8e-6*120*1000.;ck(np.max(abs(np.minimum(L,np.minimum(cap,kin))-LP))<1e-8)
  else:ck(np.all(LP==0))
  # Independent conversion from reference H to U and gravity from actual fine beds.
  hv=q86.q51.th.phase_enthalpy(T,'vapour',q86.PAR);UV=hv-RV*T;Ug=Md*(CP-R)*(T-TM)+V*UV;Ug0=Md*(CP-R)*(T0-TM);close(total(Ug-Ug0),r['netGasInternalTransferJ'],.001,'rigid gas U');close(total(CP*Md*(T-T0)+V*hv),r['rawGasEnthalpyTransferJ'],.001,'gas enthalpy');close(total(R*Md*(T-T0)+RV*V*T),r['rigidPVCorrectionJ'],.001,'gas pV correction')
  gd=total(G*Z*V);mV=total(V);zp=f['parent_z'][j];close(gd-G*zp*mV,r['vaporDatumCorrectionToParentH_J'],1e-5,'bed datum correction');close(r['rawGasEnthalpyTransferJ']-r['rigidPVCorrectionJ']+gd-G*zp*mV,r['parentHIncrementJ'],.001,'parent finite input')
  TH0=f['I0']*np.interp(T0,q86.q51.TICE,q86.q51.HICE)+f['L0']*np.interp(T0,q86.q51.TLIQ,q86.q51.HLIQ)+C*(T0-TM)+.5*G*f['L0']**2/(1000.*A)
  ground0=total(TH0+G*Z*f['initialFine'])+si['thermal_J']+si['hydro_J']+G*r['sourceBedAbsM']*si['water_kg']+r['initialQ86HeatBankJ'];ground1=total(f['E']-Ug+G*Z*(I+L))+sf['thermal_J']+sf['hydro_J']+G*r['sourceBedAbsM']*sf['water_kg']+r['dissipatedJ']+r['remainingHeatBankJ'];close(ground0,r['groundInitialJ'],.05,'initial region book');close(ground1,r['groundFinalJ'],.05,'final region book');close(ground1-ground0+total(Ug-Ug0)+gd,0.,.1,'coupled closed local energy')
  ck(abs(r['analyticBridgeEnergyResidualJ'])<.1);ck(abs(r['parentBookBridgeEnergyResidualJ'])<r['parentEnergyULPBoundJ']+.1);ck(abs(r['bridgeParentActualMassResidualKg'])<2*r['parentSigmaMassULPKg']+1e-7)
  q0=f['parent_q0'];q1=f['parent_q1'];q2=f['parent_q2'];za=f['parent_z'];ca=f['parent_area'];ck(np.all(q0[:,:,5]==0));ck(np.array_equal(q0[np.arange(r['n'])!=j],q1[np.arange(r['n'])!=j]));close(q1[j,0,5]*ca[j],mV,1e-8,'actual spherical water source');close(f['parent_Pb1'][j]-f['parent_Pb0'][j],G*mV/ca[j],2e-12,'actual sphere pressure increase');ck(r['parentPiShiftPa']==0.)
  _,a0=atm.geometry(q0,za);_,a1=atm.geometry(q1,za);ck(np.array_equal(a0['E'],f['parent_E0']));ck(np.array_equal(a1['E'],f['parent_E1']));close(a0['Pi'][j]*(a1['h'][j]-a0['h'][j])*ca[j],r['interfaceWorkJ'],.01,'interface pressure work');close(total((a1['E'][j]-a0['E'][j]))*ca[j],r['parentEIncrementJ'],.1,'represented parent energy')
  # Actual Q108 signed face water flux ledger reconstructed independently.
  fw=f['horizontalFaceWaterFlux'].sum(axis=2);li=f['horizontalEdgeLeft'].astype(int);ri=f['horizontalEdgeRight'].astype(int);dv=np.zeros_like(q1[:,:,5]);np.add.at(dv,li,-fw*30.);np.add.at(dv,ri,fw*30.);expected=q1[:,:,5]+dv/ca[:,None];ck(np.max(abs(q2[:,:,5]-expected))<1e-14);close(total(q2[:,:,5]*ca[:,None]),mV,1e-7,'actual horizontal water conservation');out=total(q2[np.arange(r['n'])!=j,:,5]*ca[np.arange(r['n'])!=j,None]);close(out,r['horizontalOutsideParentKg'],1e-9,'actual neighboring transport');ck(abs(r['horizontalEnergyResidualRelative'])<1e-12)
  if r['frac']==0.:ck(np.all(q1[:,:,5]==0));ck(np.all(q2[:,:,5]==0));ck(total(I+L+V+LP)==0.)
  if not r['access']:ck(total(V)==0.);ck(np.array_equal(q0,q1))
# Distinct mesh/time controls and pure branch parity. Same active packet on
# same parent across grouping, dt; 1280 independent remap explicitly not matched.
f=D0['cases']['valles_fine'];c=D0['cases']['valles_coarse'];s=D0['cases']['valles_fine_dt15'];z=D0['cases']['valles_zero'];p=D0['cases']['valles_pure104'];off=D0['cases']['valles_pore_off'];cold=D0['cases']['valles_cold'];
for r in (c,s,p,off,cold):close(f['singleDebitedPacketKg'],r['singleDebitedPacketKg'],1e-8,'matched footprint stock')
close(f['sourceInitialKg'],c['sourceInitialKg'],1e-8,'matched source allocation');close(f['initialQ86HeatBankJ'],c['initialQ86HeatBankJ'],1e-5,'matched heat bank');ck(f['grossFaceWaterKg']>c['grossFaceWaterKg']>0.);ck(cold['iceGroundKg']>0 and cold['liquidGroundKg']==cold['poreRetainedKg']==0.);close(off['liquidGroundKg']-f['liquidGroundKg'],f['poreRetainedKg'],1e-8,'pore only postpartition');ck(f['horizontalOutsideParentKg']>0.)
with np.load(P/f['archive']['file'])as a,np.load(P/p['archive']['file'])as b:
 for k in ('I','L','V','pore','Tf'):ck(np.max(abs(a[k]-b[k]))<1e-8)
# No silent allocation across geometry boundaries or missing coverage.
for cfg in [dict(site='unknown'),dict(site='valles',side=32),dict(site='valles',group=3),dict(site='valles',shift=(-400,0)),dict(site='valles',shift=(0,-40),n=1280),dict(site='valles',shift=(0,-87),n=1280)]:
 try:footprint(**cfg)
 except ValueError:ck(True)
 else:ck(False)
result=dict(assertions=count,heldout_geographic_points=100*len(D0['cases']),worstAbsolute=worst)
(P/'verification.json').write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n');print(result)
