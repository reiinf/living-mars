"""Independent archived conservation and optical/phase/source reconstruction."""
from model import *
from scipy.interpolate import RegularGridInterpolator
from types import SimpleNamespace
R0=json.loads((P/'results.json').read_text());checks=0;worst={}
def eq(name,a,b,rtol=0.,atol=0.):
 global checks
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape,(name,a.shape,b.shape)
 err=float(np.max(abs(a-b))) if a.size else 0.;worst[name]=max(err,worst.get(name,0.));checks+=a.size
 assert np.all(abs(a-b)<=atol+rtol*np.maximum(abs(a),abs(b))),(name,err,float(np.max(abs(a-b)/(atol+rtol*np.maximum(abs(a),abs(b))+1e-300))))
def yes(x):
 global checks
 assert bool(x);checks+=1

def physical(q,C,T,z,Rs,Cps):
 s=q[:,:,0];W=q[:,:,5];V=q[:,:,6];L=q[:,:,7];I=np.maximum(0.,W-V-L);dry=C.sum(-1);gas=C@Rs+p.Rv*V;cap=C@Cps;K=.5*np.sum(q[:,:,1:4]**2,axis=2)/s
 eq('dry q8',dry,s-W,rtol=2e-15,atol=1e-10)
 H=cap*T+V*q121.th.phase_enthalpy(T,'vapour',p)
 for phase,mass in [('ice',I),('liquid',L)]:
  k=mass>16*np.finfo(float).eps*W
  if np.any(k):H[k]+=mass[k]*q121.th.phase_enthalpy(T[k],phase,p)
 eq('thermal H',q[:,:,4],H+K,rtol=3e-13,atol=5e-6)
 Pb=G*s.sum(1);Pi=G*s[:,1];h=gas[:,0]*T[:,0]/(G*s[:,0])*np.log(Pb/Pi);E=H+K+G*s*z[:,None]+np.column_stack((-Pi*h,Pi*h));pr=np.column_stack((Pb,Pi));pv=pr*p.Rv*V/gas;pd=pr[:,:,None]*C*Rs/gas[:,:,None];eq('partial sum',pd.sum(-1)+pv,pr,rtol=1e-15,atol=1e-10)
 for phase,k in [('ice',T<=q121.th.TM),('liquid',T>q121.th.TM)]:
  ps=q121.th.psat(T[k],phase);yes(np.all(pv[k]<=ps+1e-7));cloud=(I+L)[k]>1e-9;eq('saturated phase',pv[k][cloud],ps[cloud],rtol=1e-8,atol=1e-7)
 return E,h,Pi,pd,pv,np.concatenate((C,V[:,:,None],I[:,:,None],L[:,:,None]),axis=2)

def div(edges,F,shape):
 acc=np.zeros(shape,dtype=np.longdouble);np.add.at(acc,edges[:,0],-F);np.add.at(acc,edges[:,1],F);return acc

def project_scalar(q,C,z,Rs,Cps):
 # Recover T independently by local monotone equilibrium reference (Q49).
 T=np.zeros(q.shape[:2]);out=q.copy();s=q[:,:,0];d=C.sum(-1);r=C@Rs;cp=C@Cps;over=np.column_stack((s.sum(1),s[:,1]));K=.5*np.sum(q[:,:,1:4]**2,axis=2)/s;dry=q[:,:,5]==0;T[dry]=(q[:,:,4]-K)[dry]/cp[dry]
 for i,k in zip(*np.where(~dry)):
  pp=q121.replace(p,R=float(r[i,k]/d[i,k]),cp=float(cp[i,k]/d[i,k]),g=float(G*over[i,k]/s[i,k]));b,t=q121.th.equilibrium(q[i,k:k+1],pp);T[i,k]=t[0];out[i,k]=b[0]
 return out,T

def independent_tau(q,C,T):
 drymol=C/M;mol=drymol.sum(-1);moist=q[:,:,6]*p.Rv/q113.Rg;xd=drymol/mol[:,:,None];xw=moist/(mol+moist);xc=drymol[:,:,0]/(mol+moist);s=q[:,:,0];Pb=G*s.sum(1);Pi=G*s[:,1];mid=np.column_stack(((Pb+Pi)/2,Pi/2))/100;pr=mid*(xc+(1-xc)*.75)/(.95+.05*.75);N=drymol[:,:,0]*q89.NA/1e4
 interp=RegularGridInterpolator((q89.TT,np.log(q89.PP)),q89.K,bounds_error=True);K=10**interp(np.column_stack((T.ravel(),np.log(pr.ravel()))));gt=np.column_stack((N.ravel()[:,None]*K,np.zeros((2*len(q),len(base.q119.OUT)+1)))).reshape(len(q),2,-1)
 return gt,xd,xw,xc,pr,N

def independent_scalar(t,Ts,I,gt,la,sc):
 # Actual scalar Q125 slab/scattering/stack with generalized independent
 # gas rank tau. Never evaluate variable species in Q108 phase closure.
 ce=K0*I[:,None]*OP[:,0] if la else np.zeros_like(gt);cs=K0*I[:,None]*OP[:,1] if la else np.zeros_like(gt)
 if not sc:ce=ce-cs;cs=np.zeros_like(cs)
 G0=np.divide(OP[:,2],OP[:,1],out=np.zeros(len(OP)),where=OP[:,1]>0)[None,:];ext=gt+ce;w=np.divide(cs,ext,out=np.zeros_like(ext),where=ext>0);ga=np.broadcast_to(G0,ext.shape);d,ww,gg=base.delta(ext,w,ga);R,Tr,Em=base.rt(d,ww,gg,base.MU_LW);B=base.q119.planck_full(np.r_[Ts,t]);src=Em*B[1:];U,D0=base.stack(R,Tr,src,src,.96*B[0],.04);surf=float((D0[0]-U[0]).sum());air=np.sum(U[:2]+D0[1:]-U[1:]-D0[:2],axis=1);olr=float(U[2].sum());return surf,air,olr,dict(gt=gt,ce=ce,cs=cs,R=R,Tr=Tr,Em=Em,U=U,D=D0,B=B)

def independent_context(row):
 # Independent range re-evaluation from archived Q131 measured sample.
 I=row[1:3];T=row[3:5];valid=bool(np.all((T[I>0]>=140-1e-10)&(T[I>0]<=210+1e-10)));tau=sum(I[j]*q131.kappa(float(T[j]),3.)for j in range(2) if I[j]>0) if valid else -1.
 eq('actual lab T support',row[18],float(valid));eq('843 optical lab gate',row[19],tau,rtol=2e-15,atol=1e-10)
 eq('frozen SW diagnostic',row[14],I.sum()*K0*2.5,rtol=1e-15);eq('MCS stress mass diagnostic',row[17],I.sum()/q131.MASS_BOUND,rtol=1e-15)
 M0=q131.M;V=q131.V;lat,sza,Ls=row[11:14];reg=lambda l:0 if abs(l)<=30 else 1 if l<=-50 else 2 if l>=50 else 3;light=lambda s:0 if s<85 else 1 if s>95 else 2;sel=np.array([(reg(l)==reg(lat)) and (light(s)==light(sza))for l,s in zip(M0[:,2],M0[:,4])]);A=M0[sel];B=V[sel]
 if not len(A):flags=[False]*7
 else:flags=[A[:,1].min()<=Ls<=A[:,1].max(),np.min(A[:,5]-3*A[:,6])<=row[5]<=np.max(A[:,5]+3*A[:,6]),np.min(B[:,2]-3*B[:,3])<=row[10]<=np.max(B[:,2]+3*B[:,3]),B[:,5].min()<=row[8]<=B[:,5].max(),B[:,6].min()<=row[9]<=B[:,6].max(),valid and 0<=tau<=np.max(A[:,7]+3*A[:,8]),True]
 eq('observed context flags',row[20:27],np.asarray(flags,float));eq('context sample size',row[27],float(len(A)))

q113=q121.q113

def main():
 yes(R0['modelSha']==sha((P/'model.py').read_bytes()) and R0['experimentSha']==sha((P/'experiment.py').read_bytes()))
 if (P/'sources.json').exists():
  for name,expected in json.loads((P/'sources.json').read_text())['files'].items():yes(sha((D/name).read_bytes())==expected)
 for row in R0['cases']:
  for f in row['archives']:
   pp=P/f['name'];yes(pp.stat().st_size==f['bytes'] and sha(pp.read_bytes())==f['sha256'])
  with np.load(P/row['archives'][0]['name'],allow_pickle=False) as ff:d={k:ff[k] for k in ff.files}
  with np.load(P/row['archives'][1]['name'],allow_pickle=False) as ff:ss={k:ff[k] for k in ff.files}
  with np.load(P/row['archives'][2]['name'],allow_pickle=False) as ff:spec={k:ff[k] for k in ff.files}
  q0,C0,s0,q,C,s,z,A,xyz,edge=[d[k] for k in ('initial_q','initial_C','initial_s','final_q','final_C','final_s','z','area','xyz','edges')];A=A.astype(np.longdouble);edge=edge.astype(int);area=A[:,None,None];Rs=np.array(row['Rs']);Cps=np.array(row['Cps']);omega=row['omega'];radius=q121.q109.m.radius
  E0,h0,Pi0,_,_,X0=physical(q0,C0,d['initial_T'],z,Rs,Cps);E,h,Pi,pd,pv,X=physical(q,C,d['final_T'],z,Rs,Cps);eq('derived physical E opening',E0,d['initial_E'],rtol=3e-15,atol=2e-6);eq('derived physical E ending',E,d['final_E'],rtol=3e-15,atol=2e-6)
  yes(np.all(C>=0) and np.all(C[...,5]==0));eq('water initial finite bank',q0[:,:,5].sum(1)+s0[:,0],d['bank'],rtol=1e-14,atol=1e-12);eq('global bank',np.asarray(float(A@d['bank'])),np.asarray(row['bankKg']),rtol=1e-15)
  if row['canonicalDryStockResidual'] is not None:
   kg=np.array([q113.snap[row['index']]['drySpecies'][k]['kgM2'] for k in q113.species]);eq('actual IX source',np.sum(area*C0,axis=(0,1)),kg*A.sum(),rtol=1e-12,atol=1e-5)
  # local independent signed horizontal face plus equal counterparcel & ground
  fx=d['I_h_FX'];dX=div(edge,fx,X.shape)/area;mc=d['I_mixDryPacket'];dw=d['I_mixPacket'][:,5];fw=d['I_fallPacket'][:,5];gw=d['I_ice_settled']+d['I_liquid_settled']+d['I_grant'];ge=d['I_condensate_energy']+d['I_vapour_energy'];gm=d['I_groundMomentum']
  eq('dry face+mix',C-C0,dX[:,:,:6]+np.stack((-mc,mc),axis=1),rtol=2e-9,atol=3e-9)
  eq('water face+mix+fall+ground',q[:,:,5]-q0[:,:,5],dX[:,:,6:].sum(-1)+np.column_stack((-dw+fw-gw,dw-fw)),rtol=2e-9,atol=3e-12)
  eq('surface W',s[:,0]-s0[:,0],gw,rtol=3e-12,atol=3e-12);eq('surface H/KE',s[:,1]-s0[:,1],d['I_surfaceHeat']+ge,rtol=2e-9,atol=1e-7);eq('deep H',s[:,2]-s0[:,2],d['I_deepHeat'],rtol=2e-9,atol=1e-7)
  eq('single integrated face mass',fx.sum(-1),d['I_h_F'],rtol=2e-12,atol=.01)
  ee=div(edge,d['I_h_FE'],E.shape)/A[:,None];W=d['I_h_W'];vert=sum(d['I_'+k] for k in ('mixW','mixPhi','fallW','fallPhi','heatW','heatPhi','groundW','groundPhi'));DH=-d['I_mixPacket'][:,4]+d['I_fallPacket'][:,4]+G*z*fw
  eq('energy local combined',E-E0,ee+np.column_stack((-W+DH-vert-ge-G*z*gw,W-DH+vert))+d['I_layerHeat'],rtol=3e-9,atol=3e-5)
  je=omega*radius**2*np.sum(xyz[:,:2]**2,axis=1);J0=q0[:,:,0]*je[:,None]+radius*np.cross(xyz[:,None,:],q0[:,:,1:4])[:,:,2];J=q[:,:,0]*je[:,None]+radius*np.cross(xyz[:,None,:],q[:,:,1:4])[:,:,2];dg=div(edge,d['I_h_FJP']+d['I_h_FJA'],J.shape);src=np.zeros_like(dg);np.add.at(src,edge[:,0],.5*(d['I_h_St']+d['I_h_Si']));np.add.at(src,edge[:,1],.5*(d['I_h_St']+d['I_h_Si']));vertj=fw*je+radius*np.cross(xyz,-d['I_mixPacket'][:,1:4]+d['I_fallPacket'][:,1:4])[:,2];groundj=gw*je+radius*np.cross(xyz,gm)[:,2];den=q[:,:,0]*radius*400
  eq('local axial combined',(J-J0)/den,((dg+src)/A[:,None]+np.column_stack((vertj-groundj,-vertj)))/den,atol=2e-12);eq('ground relative angular',s[:,3]-s0[:,3],radius*np.cross(xyz,gm)[:,2],rtol=1e-12,atol=2e-5)
  eq('global W',np.sum(A*(q[:,:,5].sum(1)+s[:,0]-q0[:,:,5].sum(1)-s0[:,0])),0.,atol=1e-11*max(1.,row['bankKg']))
  energy0=E0.sum(1)+s0[:,1]+s0[:,2]+G*z*s0[:,0];energy=E.sum(1)+s[:,1]+s[:,2]+G*z*s[:,0];net=A@(d['I_ASR']-d['I_OLR']);eq('global total energy',np.sum(A*(energy-energy0)),net,atol=1e-11*float(A@abs(energy0)))
  # Independent optical replay input after vertical Q121 packets, before
  # thermal/ground. Recover all phases with separate scalar Q49.
  bq,bC,bs=[ss[k] for k in ('pre_q','pre_C','pre_s')];v0=bq.copy();v0[:,0]-=ss['mixPacket'];v0[:,1]+=ss['mixPacket'];vc=bC.copy();vc[:,0]-=ss['mixDryPacket'];vc[:,1]+=ss['mixDryPacket'];v0,_=project_scalar(v0,vc,z,Rs,Cps);v0[:,0]+=ss['fallPacket'];v0[:,1]-=ss['fallPacket'];v0,T=project_scalar(v0,vc,z,Rs,Cps);Ts,Td,_=ground.surface_decode(bs,p,CS,CD)
  # Independent first-stage all-cell optical input recomputation plus actual
  # scalar Q125 SW/LW and adding solver on representative day/night rows.
  gt,xd,xw,xc,pr,N=independent_tau(v0,vc,T);dt=ss['record'][0];S=q83.sun(q121.q109.m,ss['record']);mu=S/ss['record'][3];lat=np.degrees(np.arcsin(xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);sa,la,sc=MODES[row['mode']];Iice=np.maximum(v0[:,:,5]-v0[:,:,6]-v0[:,:,7],0.);tau=K0*2.5*Iice
  eq('optics dry fraction',xd,ss['xd'],rtol=3e-15,atol=1e-14);eq('optics water mole',xw,ss['xw'],rtol=3e-12,atol=1e-14);eq('optics CO2 gas',xc,ss['xc'],rtol=3e-12,atol=1e-14);eq('opacity effective P',pr,ss['pr'],rtol=3e-12,atol=1e-10);eq('actual CO2 column',N,ss['N'],rtol=3e-15);eq('cloud mass SW tau',tau,ss['cloudTau'],rtol=2e-15,atol=1e-12)
  # Recompute Q131 first-stage geometry from raw variable pressure/temperature.
  II=Iice.sum(1);cl=II>1e-12;sig=v0[:,:,0];Pb=G*sig.sum(1);Pi=G*sig[:,1];pressureIntegral=(vc@Rs+p.Rv*v0[:,:,6])*T;scale=pressureIntegral/(G*sig);h=scale[:,0]*np.log(Pb/Pi);zm=np.column_stack((scale[:,0]*(1-Pi/(Pb-Pi)*np.log(Pb/Pi)),h+scale[:,1]))/1000;logpm=np.column_stack(((Pb*np.log(Pb)-Pi*np.log(Pi))/(Pb-Pi)-1,np.log(Pi)-1));dr=ss['cloudDiag'];eq('Q131 actual ice',dr[cl,0],II[cl],rtol=2e-15,atol=1e-12);eq('Q131 actual weights',dr[cl,5:8],np.column_stack((Pb,Pi,h))[cl],rtol=2e-15,atol=1e-10);eq('Q131 geometric height',dr[cl,8],np.sum(Iice[cl]*zm[cl],axis=1)/II[cl],rtol=2e-15,atol=1e-11);eq('Q131 geometric pressure',dr[cl,9],np.exp(np.sum(Iice[cl]*logpm[cl],axis=1)/II[cl]),rtol=2e-15,atol=1e-10);eq('Q131 mean T',dr[cl,10],np.sum(Iice[cl]*T[cl],axis=1)/II[cl],rtol=2e-15,atol=1e-10)
  diag=d['cloudDiagAll'];pp=diag[diag[...,0]>1e-12];yes(len(pp)==row['Q131']['positiveRows']);yes(np.sum(pp[:,18]==1)==row['Q131']['labSupported']);eq('Q131 counts',np.sum(pp[:,20:27],axis=0),np.asarray(row['Q131']['gateCounts'],float));yes(np.sum(np.all(pp[:,20:27]==1,axis=1)&(pp[:,18]==1))==row['Q131']['fullSampleMatches']);
  for x in pp:independent_context(x)
  for j,i0 in enumerate(spec['opticalSample']):
   i=int(i0);sf,af,olr,LW=independent_scalar(T[i],Ts[i],Iice[i],gt[i],la,sc);eff,cSW,ref,SW=base.sw(float(S[i]),float(mu[i]),float(alb[i]),tau[i],sa);frac=vc[i].sum(-1);frac/=frac.sum();H=q95.SENS*(Ts[i]-T[i,0]);Cd=q95.COND*(Ts[i]-Td[i]);F=dt*(.08*eff*frac+cSW+af);F[0]+=dt*H;Fs=dt*(.92*eff+sf-H-Cd);Fd=dt*Cd
   for name,value in LW.items():eq('scalar LW '+name,value,spec[name][j],rtol=2e-11,atol=1e-10)
   for name in ('direct','coeff'):eq('scalar SW '+name,SW[name],spec[name][j],rtol=2e-11,atol=1e-10)
   eq('scalar SW U',SW['U'],spec['swU'][j],rtol=2e-11,atol=1e-10);eq('scalar SW D',SW['D'],spec['swD'][j],rtol=2e-11,atol=1e-10);eq('scalar layered heat',F,ss['layerHeat'][i],rtol=2e-11,atol=1e-7);eq('scalar surface heat',Fs,ss['surfaceHeat'][i],rtol=2e-11,atol=1e-7);eq('scalar OLR',dt*olr,ss['OLR'][i],rtol=2e-11,atol=1e-7)
  eq('SW all cell book',ss['groundSW']+ss['airSW'].sum(1)+ss['reflected'],ss['incident'],rtol=2e-14,atol=1e-8);eq('LW all cell book',ss['surfaceLW']+ss['airLW'].sum(1)+ss['OLR'],np.zeros(len(q)),atol=2e-8);eq('TOA all cell book',ss['layerHeat'].sum(1)+ss['surfaceHeat']+ss['deepHeat'],ss['ASR']-ss['OLR'],rtol=2e-14,atol=1e-8)
  # Exact legacy optical control: give original Q130 gas rank to the new
  # purely optical algebra only, compare bytes of every radiative component.
  if row['legacyParity'] is not None:
   oldgt,oldpr=q130.gas_tau(T,v0);r1=q130.lw(Ts,T,v0,la,sc);r2=lw_from_tau(Ts,T,Iice,oldgt,la,sc)
   for a0,b0 in zip(r1[:3],r2[:3]):yes(np.array_equal(a0,b0))
   for key,val in r2[3].items():yes(np.array_equal(val,r1[3][key]))
  # Independent actual ground closure replay: start from thermal update;
  # not trusting thermal/ground output arrays. Q45 input local p from C.
  hv=v0.copy();hv[:,:,4]+=ss['layerHeat'];hv,_=project_scalar(hv,vc,z,Rs,Cps);gs=bs.copy();gs[:,1]+=ss['surfaceHeat'];gs[:,2]+=ss['deepHeat'];gg=hv.copy();gn=gs.copy();m=q121.q109.m
  for i in np.flatnonzero(ss['groundActive']):
   d0=vc[i,0].sum();rv=vc[i,0]@Rs;cp=vc[i,0]@Cps;pp=q121.replace(p,R=float(rv/d0),cp=float(cp/d0),g=float(G*hv[i,:,0].sum()/hv[i,0,0]));mi=SimpleNamespace(n=1,xyz=m.xyz[i:i+1],area=m.area[i:i+1],radius=m.radius);out,sn,flow=ground.exchange(hv[i,:1],gs[i:i+1],mi,pp,ss['record'][0],CS,CD,row['k'],ss['settleRate'][i]);gg[i,0]=out[0];gn[i]=sn[0]
   for name in ('ice_settled','deposited','evaporated','grant','condensate_energy','vapour_energy'):eq('ground actual independent '+name,flow[name][0],ss[name][i],rtol=1e-7,atol=1e-7)
  gg,_=project_scalar(gg,vc,z,Rs,Cps);eq('actual ground q closure',gg,ss['qlocal'],rtol=2e-11,atol=5e-6);eq('actual ground dry closure',vc,ss['Clocal'],rtol=1e-14,atol=1e-12);eq('actual ground s closure',gn,ss['slocal'],rtol=2e-11,atol=5e-6)
  FX=ss['h_FX'];F=ss['h_F'];lx=q121.constituent(gg,vc);don=np.where(F>=0,edge[:,0,None],edge[:,1,None]);j=np.arange(2)[None,:];eq('shared transport donor',FX,F[:,:,None]*(lx/lx.sum(-1)[...,None])[don,j],rtol=2e-11,atol=1e-6)
  if row['case']=='source_off':yes(np.count_nonzero(q[:,:,5:])==0 and np.array_equal(s[:,0],s0[:,0]))
  yes(max(row['residuals'])<2e-11);print('verified',row['case'],row['seconds'],flush=True)
 # Real Q127 cloudy input: strict Q131 sampled context must refuse even
 # when Q89 gas table supports it. Conditional frozen branch remains explicit.
 from experiment import init
 q,C,s,z,m,bank,Rs,Cps,_=init(5);q,a=q121.geometry(q,C,z,Rs,Cps);Ts=ground.surface_decode(s,p,CS,CD)[0];rec=q83.forcing(100.,100.,day=158.84863020833333)[0];diag,pos=scope_diagnosis(q,a,z,m,rec);yes(np.any(pos));bad=C.copy();bad[:,:,1]+=bad[:,:,0]*.5;bad[:,:,0]*=.5;high={**a,'Pb':a['Pb']*1e4,'Pi':a['Pi']*1e4};guards=[]
 for name,fun in [('unknown cloud scope',lambda:require_cloud_scope(diag,pos,'both','unbounded')),('strict Q131 actual positive',lambda:require_cloud_scope(diag,pos,'both','sample_context_only')),('unknown cloud mode',lambda:require_cloud_scope(diag,pos,'invented','conditional_frozen')),('unsupported dry mix',lambda:gas_tau(q,bad,a,Ts)),('gas pressure',lambda:gas_tau(q,C,high,Ts)),('liquid cloud',lambda:q130.ice(np.concatenate((q[:,:,:7],np.ones_like(q[:,:,7:8])),axis=-1)))]:
  try:fun();raise AssertionError(name)
  except ValueError as ex:guards.append([name,str(ex)])
 out=dict(checks=checks,worstAbsolute=worst,guards=guards,modelSha=sha((P/'model.py').read_bytes()),resultsSha=sha((P/'results.json').read_bytes()));(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(checks,worst,guards)
if __name__=='__main__':main()
