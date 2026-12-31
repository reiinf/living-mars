"""Finite regional water packet bridge: actual MOLA crop -> Q86/Q104 and Q108.
Only one explicitly hypothetical Q110 GRS stock; no IX, forecast or salt invention.
"""
from pathlib import Path
import hashlib,sys,importlib.util,math,json
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;REPO=D.parents[1]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q110=load('q116_q110','Q-110/model.py');atm=load('q116_atm','Q-108/model.py');q86=load('q116_q86','Q-86/model.py');q104=load('q116_q104','Q-104/model.py');geo=load('q116_q46','Q-46/watershed/model.py')
G=atm.G;R=atm.R;CP=atm.CP;RV=atm.p.Rv;TM=q86.TM;CV=CP-R
sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()
# Isolated imports only: align dry gas thermodynamics with parent Q108.
# This changes the conditional *composition parameter*, not the Q86 algorithm,
# phase gauge, native liquid solver, or any archived module file.
for mo in (q86,q104.q86,q104.q92):mo.RD=R;mo.CVD=CV

def footprint(site,side=4,group=1,shift=(0,0),n=320):
 if site not in ('valles','hellas','olympus')or type(side)is not int or side<2 or type(group)is not int or group<1 or side%group or side>12:raise ValueError('bounded real MOLA footprint')
 manifest=json.loads((REPO/'assets/regional-atlas/manifest.json').read_text());s=next(x for x in manifest['sites']if x['id']==site);f=REPO/'assets/regional-atlas'/f'{site}-mola.bin';h=sha(f)
 if h!=s['files'][f.name]['sha256']:raise ValueError('MOLA asset provenance')
 z0=np.fromfile(f,'<i2').reshape(512,512).astype(float);b=s['bounds'];y,x=(256-side//2+shift[0],256-side//2+shift[1]);dy=(b['north']-b['south'])/512;dx=(b['east']-b['west'])/512
 if not(0<=x<=512-side and 0<=y<=512-side):raise ValueError('MOLA extent')
 bb=dict(north=b['north']-y*dy,south=b['north']-(y+side)*dy,west=b['west']+x*dx,east=b['west']+(x+side)*dx);z=z0[y:y+side,x:x+side];lat,dyM,dx0,A=geo.geom(z.shape,bb)
 w=side//group;zfine=z.copy();Afine=A.copy();z=(z*A).reshape(w,group,w,group).sum(axis=(1,3))/A.reshape(w,group,w,group).sum(axis=(1,3));A=A.reshape(w,group,w,group).sum(axis=(1,3));lat2,dy2,dx2,AA=geo.geom(z.shape,bb)
 if np.max(abs(A-AA)/A)>1e-10:raise ValueError('exact area mismatch under grouping')
 me,m=q110.mesh(n)
 # This narrow footprint is admitted only if all actual vertices and centers
 # fall in the same genuine parent, and are wholly inside one supported
 # native GRS pixel. No center-only allocation spanning a boundary.
 corners=[(t,l)for t in np.linspace(bb['north'],bb['south'],side+1)for l in np.linspace(bb['west'],bb['east'],side+1)]
 pts=corners+[(float(t),float(l))for t in lat for l in np.linspace(bb['west']+dx/2,bb['east']-dx/2,side)]
 ids={q110.site_cell(t,l,m)for t,l in pts}
 if len(ids)!=1:raise ValueError('footprint crosses sphere parent boundary, no partial allocation implemented')
 parent=ids.pop();data,v,valid,nativeA=q110.source_data();native={(min(35,int((90-t)//5)),min(71,int((l+180)//5)))for t,l in pts}
 if len(native)!=1 or not valid[next(iter(native))]or me['support'][parent]!=1.:raise ValueError('footprint outside full supported single source cell')
 # Spherical parent great-circle edge vs lat/lon box: sample meridian and
 # latitude small-circle edges densely; conservative margin from every
 # great circle normal also bounds any between-sample angle displacement.
 vv=q110.q53.inward(m)[parent];edge=[]
 for t in (bb['north'],bb['south']):edge.extend((t,float(l))for l in np.linspace(bb['west'],bb['east'],257))
 for l in (bb['west'],bb['east']):edge.extend((float(t),l)for t in np.linspace(bb['north'],bb['south'],257))
 ll=np.deg2rad(edge);vec=np.column_stack((np.cos(ll[:,0])*np.cos(ll[:,1]),np.cos(ll[:,0])*np.sin(ll[:,1]),np.sin(ll[:,0])))
 margin=float(np.min(vec@vv.T));step=math.radians(max(bb['east']-bb['west'],bb['north']-bb['south'])/256)
 if margin<=step:raise ValueError('insufficient strict parent edge inclusion certificate')
 g=q86.q48.Grid(z,A,dx2*np.cos(np.radians(lat2)),dy2)
 return dict(site=site,g=g,parent=parent,bounds=bb,z=z,A=A,zfine=zfine,Afine=Afine,original=np.array([y,x,side]),group=group,sha=h,margin=margin,margin_step=step,mesh=me,m=m,native=list(next(iter(native))))

def atmosphere(fp,T):
 n=fp['m'].n;m,z,s,t,u=atm.q84.setup(2 if n==320 else 3,terrain=True);j=fp['parent'];t=t.copy();t[j,0]=T
 q=np.zeros((n,2,8));q[:,:,0]=s;q[:,:,1:4]=s[:,:,None]*u;q[:,:,4]=CP*s*t+.5*s*np.sum(u*u,axis=2)
 q,a=atm.geometry(q,z);return q,a,z,m

def run(site,group=1,n=320,shift=(0,0),T=280.,f=.1,active_fraction=.001,access=True,source_on=True,percolation=True,method='Q86',dt=30.):
 if not (group in (1,2) and 0<=active_fraction<=1 and 0<=f<=1 and 155<T<310 and type(access)is bool and type(source_on)is bool and type(percolation)is bool and method in ('Q86','Q104-pure')):raise ValueError('scenario controls')
 fp=footprint(site,group=group,shift=shift,n=n);g=fp['g'];j=fp['parent'];A=g.area.reshape(g.shape);z=fp['z'];q0,a0,za,m=atmosphere(fp,T);a=m.area
 bank=q110.admit('conditional_GRS',['GRS_NEAR_SURFACE_POOL'],n,density=1600,thickness=.5,accessible_fraction=f)['water']*a
 # Footprint receives same parent-normalized mass/area, not extra native WEH.
 # Only a declared fraction of this potential slice enters active local dynamics.
 density=bank[j]/a[j];potential=A*density;active=potential*active_fraction;packet=float(np.sum(active,dtype=np.longdouble));remaining=bank.copy();remaining[j]-=packet
 if packet>bank[j]or remaining[j]<0.:raise ValueError('double debit or insufficient stock')
 # In matching coarse/fine, source takes a fixed fraction of one *same*
 # native 2x2 block; no whole regional stock concentrated in a cell.
 block=(np.indices(g.shape)[0]<2/group)&(np.indices(g.shape)[1]<2/group)
 srcwater=active*block*.25;fineW=active-srcwater;M=float(np.sum(srcwater,dtype=np.longdouble));srcidx=0;zsrc=float(np.max(fp['zfine'][:2,:2])+2.)
 src=q86.q74.Ice(srcidx,zsrc-g.z0,float(np.sum(A[block])),M,max(1.,M*500.),270.,0.)
 # Conditional initial surface material heat and gas contact depth. Q86 gas is
 # an escrow slice of parent dry mass; dry mass does not get added on return.
 # Ice/liquid initialization is an explicit matched local condition, not a
 # predicted thaw. Saline Q104 branch cannot be inferred from WEH; S=0 only.
 # One finite material heat-capacity proxy: subtract activated water mass
 # before assigning substrate sensible capacity, and move source capacity
 # from the same regional book (no extra substrate heat).
 Cfull=(A*1600*.5-active)*800.;C=Cfull.copy();sourceC=max(1.,M*500.)
 if M>0:C-=sourceC*srcwater/M
 else:C.flat[0]-=sourceC
 if np.any(C<=0):raise ValueError('finite substrate capacity allocation')
 Vg=A*.1;dryP=float(a0['Pb'][j]);Md=dryP*Vg/(R*T)
 if float(Md.sum())>q0[j,0,0]*a[j] or float(Md.sum())>q0[j,0,0]*float(A.sum()):raise ValueError('dry parcel escrow exceeds parent/footprint')
 II=fineW if T<TM else np.zeros_like(fineW);LL=fineW-II;bankJ=M*250000.;duration=120.;power=[q86.q74.Power(0.,duration,bankJ/duration)]
 if method=='Q86':
  rr=q86.AirRouting(g,src,T,C,Vg,dryP,0.,access=access,initial_ice=II,initial_liquid=LL).simulate(power,bankJ,duration_s=duration,thermal_dt_s=30.,route_dt_s=dt,enabled=source_on,record=4)
  last=rr['rows'][-1];first=rr['rows'][0];L=rr['liquid'];I=rr['ice'];V=rr['vapor'];Tf=rr['temperature'];E=rr['energy'];sf=last['source'];si=first['source'];diss=last['source_dissipated_J']+last['face_dissipated_J'];bankEnd=last['remaining_heat_bank_J'];gross=last['gross_face_water_kg'];debit=last['source_debit_kg'];maxroute=rr['max_total_residual_J']
 else:
  # Actual Q104 dispatcher with no NaCl allocation; Q92 receives inherited pure Q86 phase.
  src2=q104.b.Ice(srcidx,zsrc-g.z0,float(np.sum(A[block])),M,max(1.,M*500.),270.,0.)
  p2=[q104.b.Power(0.,duration,bankJ/duration)]
  rr=q104.Routing(g,src2,fineW,np.zeros_like(fineW),T,C,Vg,dryP,0.,access).simulate(p2,bankJ,duration,30.,dt,source_on,record=4)
  last=rr['rows'][-1];first=rr['rows'][0];field=rr['fields'];L=field['liquid_water'];I=field['ice'];V=field['vapor'];Tf=field['t']+TM;E=field['E'];sf=last['source'];si=first['source'];diss=last['Dsrc']+last['Dface'];bankEnd=last['bank'];gross=last['gross_W'];debit=last['source_debit'];maxroute=rr['max_error']['total_error']
 # Explicit optional percolation operator: actual Q48 one-cell bounded sink,
 # no lateral faces, conditional contact/cap/rate; its removed volume is
 # retained as immobile subsurface water, not deleted or added globally.
 Pore=np.zeros_like(L);poreEnergy=np.zeros_like(L);sinkPE=np.zeros_like(L)
 if percolation:
  for idx in np.ndindex(L.shape):
   cell=q86.q48.Grid.rectangular([[0.]],1.,float(A[idx]));vol=float(L[idx]/1000.);contact=float(A[idx]*.001);cap=float(active[idx]/1000.*.02)
   res=q86.q48.evolve(cell,[[vol]],duration_s=duration,dt_s=duration,mobile=True,infiltration_area=contact,infiltration_rate=8e-6,infiltration_capacity=cap,record=1)
   Pore[idx]=float(res['infiltration'][0,0])*1000.;sinkPE[idx]=res['rows'][-1]['removed_PE_J']
   poreEnergy[idx]=Pore[idx]*float(np.interp(Tf[idx],q86.q51.TLIQ,q86.q51.HLIQ))+G*z[idx]*Pore[idx]+sinkPE[idx]
 remainL=L-Pore
 # Parent energy update. Q86 combines U and condensed H, gas U reference
 # relative TM. The dry parcel is escrow, returned with same mass. Transfer
 # ΔU_gas once, and actual vapor gravitational datum g*z_fine. Explicit
 # pressure-volume conversion correction from the would-be enthalpy flux.
 Ugas0=Md*CV*(T-TM);Ugas=Md*CV*(Tf-TM)+V*np.vectorize(q86.uv)(Tf);Hd0=CP*Md*T;Hd=CP*Md*Tf;hv=np.vectorize(q86.uv)(Tf)+RV*Tf
 dU=float(np.sum(Ugas-Ugas0,dtype=np.longdouble));rawH=float(np.sum(Hd-Hd0+V*hv,dtype=np.longdouble));dPV=float(np.sum(R*Md*(Tf-T)+RV*V*Tf,dtype=np.longdouble));mv=float(np.sum(V,dtype=np.longdouble));gv=float(np.sum(G*z*V,dtype=np.longdouble));datum=gv-G*za[j]*mv;dH=dU+datum
 q1=q0.copy();q1[j,0,0]+=mv/a[j];q1[j,0,5]+=mv/a[j];q1[j,0,6]+=mv/a[j];q1[j,0,4]+=dH/a[j]
 q1,a1=atm.geometry(q1,za);work=float(a0['Pi'][j]*(a1['h'][j]-a0['h'][j])*a[j]);dParent=float(np.sum((a1['E'][j]-a0['E'][j]).astype(np.longdouble))*a[j]);deltaQmass=float((q1[j,0,0]-q0[j,0,0])*a[j]);parentW=float(q1[j,0,5]*a[j]);
 # Ground-only ledger includes source material, dissipated energy, hydro depth,
 # explicit remainder of heat bank, and actual absolute bed datum. Do not retain
 # exported vapor or its energy as a second surface pool. Pore sink stays same
 # bed datum, carries exact outgoing shallow-water mechanical energy.
 thermal_source0=si['thermal_J'];thermal_source1=sf['thermal_J'];source0=thermal_source0+si['hydro_J']+G*zsrc*si['water_kg'];source1=thermal_source1+sf['hydro_J']+G*zsrc*sf['water_kg'];
 E0=II*np.interp(T,q86.q51.TICE,q86.q51.HICE)+LL*np.interp(T,q86.q51.TLIQ,q86.q51.HLIQ)+C*(T-TM)+.5*G*LL*LL/(1000.*A)
 ground0=float(np.sum((E0+G*z*fineW).astype(np.longdouble)))+source0+bankJ
 beforeSink=E-Ugas+G*z*(I+L);afterSurface=beforeSink-poreEnergy
 ground1=float(np.sum(afterSurface.astype(np.longdouble))+np.sum(poreEnergy.astype(np.longdouble)))+source1+diss+bankEnd
 groundW=float(np.sum((I+remainL+Pore).astype(np.longdouble))+sf['water_kg']);bridgeMass=(groundW+parentW)-packet
 # Actual conservative horizontal operator after the fine packet is returned;
 # compare its own water budget with pre-step atmospheric W, no ground source.
 q2,hd=atm.step(q1,za,m,30.);q2,a2=atm.geometry(q2,za)
 hmass=float(np.sum(a[:,None].astype(np.longdouble)*q2[:,:,5],dtype=np.longdouble));hoff=float(np.sum(a[np.arange(n)!=j,None].astype(np.longdouble)*q2[np.arange(n)!=j,:,5],dtype=np.longdouble))
 horizontalE=float(np.sum(a[:,None].astype(np.longdouble)*(a2['E']-a1['E']),dtype=np.longdouble));hE0=float(np.sum(a[:,None].astype(np.longdouble)*a1['E'],dtype=np.longdouble))
 # Quantify floating representation bounds without post-hoc mass/energy normalization.
 massUlp=float(np.spacing(q0[j,0,0])*a[j]);energyUlp=float((np.sum(np.spacing(np.abs(a0['E'][j])))+np.sum(np.spacing(np.abs(a1['E'][j])))+np.spacing(abs(q0[j,0,4])))*a[j])
 groundColumns=np.zeros((n,4));groundColumns[j]=[float(I.sum()),float(remainL.sum()),float(Pore.sum()),sf['water_kg']]
 representedRemainingError=float((np.longdouble(remaining[j])-np.longdouble(bank[j]))+np.longdouble(packet))
 representedGlobalWaterError=representedRemainingError+bridgeMass
 if abs(deltaQmass-mv)>2*massUlp+1e-7:raise ValueError('parent sigma representation exceeds ULP bound')
 if abs(hmass-parentW)>1e-7+1e-12*parentW:raise ValueError('horizontal water unclosed')
 # Parent per-area updates may suffer cancellation at enormous cell mass.
 ledgerClosure=(ground1-ground0)+dParent;analyticClosure=(ground1-ground0)+dU+gv
 phaseI=float(np.sum(I));phaseL=float(np.sum(remainL));phaseP=float(np.sum(Pore));
 result=dict(site=site,n=n,group=group,shift=shift,T=T,frac=f,active_fraction=active_fraction,method=method,access=access,source_on=source_on,percolation=percolation,dt=dt,parent=j,bounds=fp['bounds'],nativeGRS=fp['native'],MOLA_SHA=fp['sha'],parentInclusionMargin=fp['margin'],parentEdgeAngularStep=fp['margin_step'],parentAreaM2=float(a[j]),footprintAreaM2=float(A.sum()),footprintParentAreaFraction=float(A.sum()/a[j]),parentTotalConditionalBankKg=float(bank[j]),singleDebitedPacketKg=packet,remainingParentBankKg=float(remaining[j]),conditionalFootpointColumnKgM2=density,activationFraction=active_fraction,sourceInitialKg=M,sourceFinalKg=sf['water_kg'],sourceSubstrateCapacityJK=sourceC,regionalFullSubstrateCapacityJK=float(Cfull.sum()),sourceStateInitial=si,sourceStateFinal=sf,sourceBedAbsM=zsrc,sourceDebitKg=debit,grossFaceWaterKg=gross,iceGroundKg=phaseI,liquidGroundKg=phaseL,poreRetainedKg=phaseP,exportedVaporKg=mv,atmosphericWaterKg=parentW,actualAtmosphereMassIncrementKg=deltaQmass,atmosphericVaporAfterProjectionKg=float(q1[j,0,6]*a[j]),atmosphericIceAfterProjectionKg=float((q1[j,0,5]-q1[j,0,6]-q1[j,0,7])*a[j]),groundWKg=groundW,parentDryEscrowKg=float(Md.sum()),parentDryEscrowFraction=float(Md.sum()/(q0[j,0,0]*a[j])),initialQ86HeatBankJ=bankJ,remainingHeatBankJ=bankEnd,dissipatedJ=diss,rawGasEnthalpyTransferJ=rawH,rigidPVCorrectionJ=dPV,netGasInternalTransferJ=dU,vaporDatumCorrectionToParentH_J=datum,parentHIncrementJ=dH,parentEIncrementJ=dParent,interfaceWorkJ=work,parentPbBeforePa=float(a0['Pb'][j]),parentPbAfterPa=float(a1['Pb'][j]),parentPiShiftPa=float(a1['Pi'][j]-a0['Pi'][j]),parentHShiftM=float(a1['h'][j]-a0['h'][j]),groundInitialJ=ground0,groundFinalJ=ground1,regionalOperatorMaxLedgerErrorJ=maxroute,bridgeMassResidualKg=bridgeMass,bridgeParentActualMassResidualKg=deltaQmass-mv,analyticBridgeEnergyResidualJ=analyticClosure,parentBookBridgeEnergyResidualJ=ledgerClosure,PVConversionResidualJ=rawH-dPV-dU,pressureIncrementResidualPa=float((a1['Pb'][j]-a0['Pb'][j])-G*parentW/a[j]),groundWaterCorrectionResidualKg=groundW+mv-packet,offParentAirExact=bool(np.array_equal(q0[np.arange(n)!=j],q1[np.arange(n)!=j])),parentSigmaMassULPKg=massUlp,parentEnergyULPBoundJ=energyUlp,representedRemainingBankErrorKg=representedRemainingError,representedWholeTrackedWaterResidualKg=representedGlobalWaterError,horizontalStepSeconds=30.,horizontalWaterKg=hmass,horizontalOutsideParentKg=hoff,horizontalWaterResidualKg=hmass-parentW,horizontalEnergyResidualRelative=horizontalE/max(1.,abs(hE0)),horizontalMaxDonorFraction=float(np.max(hd['donor'])),horizontalPhaseResidualPa=float(hd['supersatPa']))
 arrays=dict(A=A,z=z,zfine=fp['zfine'],Afine=fp['Afine'],initialActive=active,sourceAllocation=srcwater,initialFine=fineW,I0=II,L0=LL,substrateC=C,fullSubstrateCapacity=Cfull,contactGasVolume=Vg,escrowDry=Md,Tf=Tf,L=L,I=I,V=V,E=E,pore=Pore,poreEnergy=poreEnergy,sinkPE=sinkPE,remainingSurfaceL=remainL,groundSurfaceEnergy=afterSurface,initialGroundE=E0,finalGasU=Ugas,initialGasU=Ugas0,parentGroundBankInitial=bank,parentGroundBankRemaining=remaining,parent_q0=q0,parent_q1=q1,parent_area=a,parent_z=za,parent_Pb0=a0['Pb'],parent_Pb1=a1['Pb'],parent_E0=a0['E'],parent_E1=a1['E'],parent_interfaceH0=a0['h'],parent_interfaceH1=a1['h'],parent_q2=q2,parent_E2=a2['E'],parent_Pb2=a2['Pb'],parentGroundReturnedPhaseMass=groundColumns,airTransferMassKg=np.array([mv]),parentGroundActiveEnergyJ=np.array([ground0,ground1]),horizontalFaceWaterFlux=hd['Fspecies'][:,:,1:].copy(),horizontalEdgeLeft=m.l,horizontalEdgeRight=m.r)
 return result,arrays
