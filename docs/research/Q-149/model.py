"""One exact Q110 lineage: actual Q132 final global atmosphere+ground re-partitioned
onto Q116 actual geometry. Repeated Q134 contact/settling, Q140 terrain runoff.
Historical sampled/aggregate flux is evidence only, not a second mass source."""
from pathlib import Path
import math,sys,importlib.util,hashlib
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
sys.path.insert(0,str(D/'Q-134'));q134=load('q149_q134','Q-134/model.py');sys.path.pop(0)
q140=load('q149_q140','Q-140/model.py');q122=q134.q122;q116=q122.q116;base=q134.base;q114=q134.q114;atm=q134.atm;G,CS,CD,OMEGA=q134.G,q134.CS,q134.CD,q134.OMEGA
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()

def opening(case='held',site='hellas',active=False,warm=False):
 if case not in ('held','pericold') or site not in ('hellas','valles') or type(active)is not bool or type(warm)is not bool:raise ValueError('scope')
 file=D/'Q-132'/f'{case}-cumulative.npz';old=np.load(file,allow_pickle=False)
 geomfile=D/'Q-116'/('hellas_heldout.npz' if site=='hellas' else 'valles_fine.npz');local=np.load(geomfile,allow_pickle=False);fp=q116.footprint(site,shift=(2,-2)if site=='hellas'else(0,0));m=fp['m'];j=fp['parent'];A=fp['A'];z=old['z'];q=old['final_q'].copy();s=old['final_s'].copy();S=s[j].copy()
 if not np.array_equal(A,local['A']) or not np.array_equal(fp['z'],local['z']) or not np.array_equal(old['area'],m.area) or not np.array_equal(old['xyz'],m.xyz) or not np.array_equal(local['parent_area'],m.area) or not np.array_equal(local['parent_z'],z):raise ValueError('exact parent and crop geometry')
 # Exact same Q110 bank definition as Q101 selected subset. Entire selected
 # original stock already in actual Q132 q/s. Deduct it from full bank ONCE.
 bank0=local['parentGroundBankInitial'].copy();sel=old['bank']*m.area
 support=old['bank']>0
 if not np.array_equal(sel[support],bank0[support]):raise ArithmeticError('different stock definitions: no merge')
 bank=bank0-sel
 if np.any(bank<0):raise ArithmeticError('double bank debit')
 frac=A.sum()/m.area[j];bg=1-frac
 Ts,Td,L=q114.ground.surface_decode(s[j:j+1],q114.p,CS,CD);Ts=float(Ts[0]);Td=float(Td[0]);L=float(L[0])
 # Use original Q132/Q114 substrate capacity per area, not another Q116
 # capacity. Historical Q116 activated water is NOT reintroduced.
 C=CS*A;share=S[0]*A;Lshare=L*A;Ishare=share-Lshare;T=np.full_like(A,Ts)
 I=Ishare.copy() if active else np.zeros_like(A);Li=Lshare.copy()if active else np.zeros_like(A)
 inactive=0. if active else float(share.sum(dtype=np.longdouble))
 inactiveI=Ishare-I;inactiveL=Lshare-Li
 s[j]*=bg; # all four extensive area-normalized surface reservoirs split
 sea0=q122.solidH(T,I,Li,C,A);newActualE=np.sum(sea0+G*fp['z']*(I+Li),dtype=np.longdouble)
 # Original removed ground heat includes Q45 absolute sensible gauge and
 # deep store; freeze the opening basis difference, terrain datum mapping,
 # and withheld preexisting water enthalpy/grav in explicit inactive E.
 removed=s.dtype.type(1.)*np.longdouble(A.sum())*(np.longdouble(S[1])+np.longdouble(S[2])+np.longdouble(G*z[j])*np.longdouble(S[0]))
 fixedE=np.longdouble(removed)-newActualE;deepE0=np.longdouble(CD*Td)*np.longdouble(A.sum())
 xyz=q122.fineXYZ(fp);rf2=m.radius**2*np.sum(xyz[...,:2]**2,axis=-1);rp2=m.radius**2*np.sum(m.xyz[j,:2]**2)
 removedJ=np.longdouble(A.sum())*(np.longdouble(OMEGA*rp2)*np.longdouble(S[0])+np.longdouble(S[3]))
 fixedJ=removedJ-np.sum(np.longdouble(OMEGA)*rf2.astype(np.longdouble)*(I+Li).astype(np.longdouble),dtype=np.longdouble)
 # Explicit counterfactual opening warming by debit FROM THE SAME original
 # deep share; no geothermal/sun pulse. No change to old Q132 trajectory.
 if warm:
  T=np.full_like(T,280.);Li=I+Li;I=np.zeros_like(I)
  dE=np.sum((q122.solidH(T,I,Li,C,A)-sea0).astype(np.longdouble),dtype=np.longdouble)
  deepE=deepE0-dE
  if dE<0 or deepE<np.longdouble(CD*155)*A.sum():raise ValueError('insufficient preexisting deep energy')
  fixedE-=dE
 else:dE=np.longdouble(0.);deepE=deepE0
 B0=base.book(q,s,z,m,T,I,Li,C,fp,OMEGA,fixedE,fixedJ)
 actual=np.sum(m.area[:,None].astype(np.longdouble)*old['final_book'].astype(np.longdouble),axis=0,dtype=np.longdouble);qc=B0.copy();qc[1]+=np.longdouble(inactive)
 residual=qc-actual;den=np.maximum(abs(actual),1.)
 if max(abs(residual)/den)>2e-12:raise ArithmeticError(('opening partition',residual))
 total0=bank0.astype(np.longdouble).sum();total1=bank.astype(np.longdouble).sum()+qc[1];massres=total1-total0
 if abs(massres)>0.25:raise ArithmeticError(('one lineage',massres))
 return dict(fp=fp,m=m,z=z,q=q,s=s,T=T,I=I,L=Li,C=C,bg=bg,bank0=bank0,bank=bank,selected=sel,inactive=inactive,inactiveI=inactiveI,inactiveL=inactiveL,extraE=fixedE,extraJ=fixedJ,openingShare=share,openingSurfaceT=Ts,openingDeepT=Td,openingDeepTAfter=float(deepE/(CD*A.sum())),warmingExistingDeepDebitJ=float(dE),openingResidual=np.asarray(residual,float),bankResidual=float(massres),openingQ132Book=np.asarray(actual,float),sourceSHA=sha(file),geometrySHA=sha(geomfile),Q132SurfaceShareE=float(removed),Q132SurfaceShareJ=float(removedJ),openingFineBook=np.asarray(qc,float))

def step(q,s,T,I,L,tag,x,dt,contact,settle,route_on,e,jextra):
 # Actual Q134 repeats and advances actual 320×2 q. No Q132 radiation
 # applied a second time; future forcing omitted (conditional stand).
 qn,sn,Tn,In,Ln,e,jextra,r,ar=q134.step(q,s,T,I,L,x,dt,contact,True,1000.,3e-7,3e-6,OMEGA,e,jextra,True,settle,True)
 dm=ar['contact_dm'];W0=I+L;removed=np.maximum(0.,dm)*np.divide(tag,W0,out=np.zeros_like(tag),where=W0>0)
 if np.any(removed>tag+1e-10):raise ArithmeticError('tag finite contact')
 tagn=tag-removed+ar['fine_fineDepositKg']
 if np.any(tagn>In+Ln+1e-8):raise ArithmeticError('tag finite ground')
 ta,rr=q140.route(x['fp'],Tn,In,Ln,x['C'],tagn,dt,1,OMEGA,route_on)
 Tn,In,Ln,tagfinal=[ta[key]for key in ('T1','I1','L1','tag1')]
 e+=rr['faceDissJ'];jextra+=rr['groundAngularRemap']
 ar.update(**{'route_'+k:v for k,v in ta.items()},tagOpening=tag,tagEvaporated=removed,tagBeforeRoute=tagn,tagFinal=tagfinal,postRouteExtra=np.array([float(e),float(jextra)]),postRouteT=Tn,postRouteI=In,postRouteL=Ln)
 r.update(route=rr,tagEvaporatedKg=float(removed.sum()),tagFinalKg=float(tagfinal.sum()),contactEvapKg=float(np.maximum(dm,0.).sum()),contactDepKg=float(-np.minimum(dm,0.).sum()))
 return qn,sn,Tn,In,Ln,tagfinal,e,jextra,r,ar
