"""Independent archive ledger from raw q8, six dry masses and signed flows."""
from model import *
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
 # Independent Q49 equation reconstruction, not calling Q121 geometry.
 s=q[:,:,0];W=q[:,:,5];V=q[:,:,6];L=q[:,:,7];I=np.maximum(0.,W-V-L);dry=C.sum(-1);gas=C@Rs+p.Rv*V;cap=C@Cps;K=.5*np.sum(q[:,:,1:4]**2,axis=2)/s
 eq('dry q8',dry,s-W,rtol=2e-15,atol=1e-10)
 H=cap*T+V*th.phase_enthalpy(T,'vapour',p)
 for phase,mass in [('ice',I),('liquid',L)]:
  k=mass>16*np.finfo(float).eps*W
  if np.any(k):H[k]+=mass[k]*th.phase_enthalpy(T[k],phase,p)
 eq('thermal H',q[:,:,4],H+K,rtol=3e-13,atol=5e-6)
 Pb=G*s.sum(1);Pi=G*s[:,1];h=gas[:,0]*T[:,0]/(G*s[:,0])*np.log(Pb/Pi);E=H+K+G*s*z[:,None]+np.column_stack((-Pi*h,Pi*h));pr=np.column_stack((Pb,Pi));pv=pr*p.Rv*V/gas;pd=pr[:,:,None]*C*Rs/gas[:,:,None];eq('partial sum',pd.sum(-1)+pv,pr,rtol=1e-15,atol=1e-10)
 for phase,k in [('ice',T<=th.TM),('liquid',T>th.TM)]:
  ps=th.psat(T[k],phase);yes(np.all(pv[k]<=ps+1e-7));cloud=(I+L)[k]>1e-9;eq('saturated phase',pv[k][cloud],ps[cloud],rtol=1e-8,atol=1e-7)
 return E,h,Pi,pd,pv,np.concatenate((C,V[:,:,None],I[:,:,None],L[:,:,None]),axis=2)

def div(edges,F,shape):
 acc=np.zeros(shape,dtype=np.longdouble);np.add.at(acc,edges[:,0],-F);np.add.at(acc,edges[:,1],F);return acc

def stage_state(q,C,z,Rs,Cps):
 # Recover T independently by local monotone equilibrium reference (Q49).
 T=np.zeros(q.shape[:2]);s=q[:,:,0];d=C.sum(-1);r=C@Rs;cp=C@Cps;over=np.column_stack((s.sum(1),s[:,1]));K=.5*np.sum(q[:,:,1:4]**2,axis=2)/s;dry=q[:,:,5]==0;T[dry]=(q[:,:,4]-K)[dry]/cp[dry]
 for i,k in zip(*np.where(~dry)):
  pp=replace(p,R=float(r[i,k]/d[i,k]),cp=float(cp[i,k]/d[i,k]),g=float(G*over[i,k]/s[i,k]));b,t=th.equilibrium(q[i,k:k+1],pp);T[i,k]=t[0];eq('scalar phase replay',q[i,k,6:8],b[0,6:8],rtol=2e-10,atol=5e-10)
 return physical(q,C,T,z,Rs,Cps)

def main():
 assert R0['modelSha']==sha((P/'model.py').read_bytes()) and R0['experimentSha']==sha((P/'experiment.py').read_bytes())
 for name,expected in json.loads((P/'sources.json').read_text())['files'].items():yes(sha((D/name).read_bytes())==expected)
 for row in R0['cases']:
  for f in row['archives']:
   pp=P/f['name'];yes(pp.stat().st_size==f['bytes'] and sha(pp.read_bytes())==f['sha256'])
  with np.load(P/row['archives'][0]['name'],allow_pickle=False) as ff: d={k:ff[k] for k in ff.files}
  with np.load(P/row['archives'][1]['name'],allow_pickle=False) as ff: ss={k:ff[k] for k in ff.files}
  q0,C0,q,C,z,A,xyz,edge=[d[k] for k in ('q0','C0','q','C','z','area','xyz','edges')];A=A.astype(np.longdouble);edge=edge.astype(int);area=A[:,None,None];Rs=np.array(row['Rs']);Cps=np.array(row['Cps']);omega=row['omega'];radius=q109.m.radius
  E0,h0,Pi0,_,_,X0=physical(q0,C0,d['T0'],z,Rs,Cps);E,h,Pi,pd,pv,X=physical(q,C,d['T'],z,Rs,Cps);eq('O2/dry partial',pd,d['dryPP'],rtol=2e-15,atol=1e-12);eq('water partial',pv,d['pv'],rtol=2e-15,atol=1e-12)
  yes(np.all(C>=0) and np.all(C[...,5]==0));yes(float(A@d['bank'])==row['bankKg']);eq('water local finite initial',q0[:,:,5].sum(1)+d['ground'],d['bank'],rtol=1e-14,atol=1e-12)
  if row['canonicalDryStockResidual'] is not None:
   kg=np.array([q113.snap[row['index']]['drySpecies'][k]['kgM2'] for k in q113.species]);eq('actual IX source',np.sum(area*C0,axis=(0,1)),kg*A.sum(),rtol=1e-12,atol=1e-5)
  eq('dry global',np.sum(area*(C-C0),axis=(0,1)),np.zeros(6),atol=1e-12*float(A@q0[:,:,0].sum(1)))
  # Independent per-cell dry and total-water integrated signed shared face +
  # local equal-packet and ice-only motion. Phase repartition cannot change W.
  fx=d['I_FX'];dX=div(edge,fx,X.shape)/area;mc=d['I_mixDryPacket'];dw=d['I_mixPacket'][:,5];fw=d['I_fallPacket'][:,5]
  eq('dry face+mix',C-C0,dX[:,:,:6]+np.stack((-mc,mc),axis=1),rtol=2e-9,atol=2e-9)
  eq('water face+mix+fall',q[:,:,5]-q0[:,:,5],dX[:,:,6:].sum(-1)+np.column_stack((-dw+fw,dw-fw)),rtol=2e-9,atol=3e-12)
  eq('single integrated face mass',fx.sum(-1),d['I_F'],rtol=2e-12,atol=.01)
  ee=div(edge,d['I_FE'],E.shape)/A[:,None];W=d['I_W'];vert=d['I_mixW']+d['I_mixPhi']+d['I_fallW']+d['I_fallPhi'];DH=-d['I_mixPacket'][:,4]+d['I_fallPacket'][:,4]+G*z*fw
  eq('energy local combined',E-E0,ee+np.column_stack((-W+DH-vert,W-DH+vert)),rtol=3e-9,atol=2e-5)
  # Momentum axial: actual outward signed shared FJP+FJA and actual St/Si
  # torque, with local transfer of relative momentum and absolute planetary stock.
  je=omega*radius**2*np.sum(xyz[:,:2]**2,axis=1);J0=q0[:,:,0]*je[:,None]+radius*np.cross(xyz[:,None,:],q0[:,:,1:4])[:,:,2];J=q[:,:,0]*je[:,None]+radius*np.cross(xyz[:,None,:],q[:,:,1:4])[:,:,2];dg=div(edge,d['I_FJP']+d['I_FJA'],J.shape);src=np.zeros_like(dg);np.add.at(src,edge[:,0],.5*(d['I_St']+d['I_Si']));np.add.at(src,edge[:,1],.5*(d['I_St']+d['I_Si']));vertj=fw*je+radius*np.cross(xyz,-d['I_mixPacket'][:,1:4]+d['I_fallPacket'][:,1:4])[:,2]
  eq('global axial',np.sum(A[:,None]*(J-J0),dtype=np.longdouble),np.sum(d['I_St']+d['I_Si'],dtype=np.longdouble),atol=1e-12*float(A@q0[:,:,0].sum(1))*radius*400)
  eq('local axial combined',(J-J0)/(q[:,:,0]*radius*400),( (dg+src)/A[:,None]+np.column_stack((vertj,-vertj)) )/(q[:,:,0]*radius*400),atol=2e-12)
  # Sample first exact actual stage: independent direct donor packets and
  # retained species account; reconstruct both actual stable projections.
  bef,bc,ah,ahc,af,afc=[ss[k] for k in ('before','beforeC','afterH','afterHC','after','afterC')];B,*_=stage_state(bef,bc,z,Rs,Cps);EH,*_=stage_state(ah,ahc,z,Rs,Cps);EA,*_=stage_state(af,afc,z,Rs,Cps);bX=constituent(bef,bc);F=ss['h_F'];FX=ss['h_FX'];left,right=edge.T;don=np.where(F>=0,left[:,None],right[:,None]);j=np.arange(2)[None,:];frac=bX/bX.sum(-1)[...,None];eq('single donor sample',FX,F[:,:,None]*frac[don,j],rtol=2e-15,atol=1e-6);step=d['stats'][0,1];rawX=bX+step*div(edge,FX,bX.shape)/area
  eq('sample dry mass',ahc,rawX[:,:,:6],rtol=2e-15,atol=1e-10);eq('sample water mass',ah[:,:,5],rawX[:,:,6:].sum(-1),rtol=2e-15,atol=1e-12)
  eq('sample dry vertical',afc-ahc,np.stack((-ss['v_mixDryPacket'],ss['v_mixDryPacket']),axis=1),rtol=2e-9,atol=1e-10)
  eq('sample energy horizontal',EH-B,step*div(edge,ss['h_FE'],EH.shape)/A[:,None]+np.column_stack((-ss['h_W'],ss['h_W'])),rtol=1e-9,atol=2e-5)
  eq('sample energy vertical',EA.sum(1),EH.sum(1),rtol=2e-15,atol=2e-5)
  yes(max(row['maxResidual'][:5])<2e-11);print('verified',row['mode'],row['seconds'],flush=True)
 # Negative unsupported guards independently exercised with actual archive.
 guards=[]
 q,C,z,m,bank,ground,Rs,Cps,_=__import__('experiment').init();
 for reason,fun in [('unknown other',lambda:geometry(q,np.concatenate((C[:,:,:5],np.ones_like(C[:,:,5:6])),axis=-1),z)),('negative constituent',lambda:geometry(q,np.where(C>0,-C,C),z)),('wrong stock',lambda:geometry(q,C*.9,z)),('huge step',lambda:horizontal(q,C,z,m,1e8)),('invalid mixing',lambda:vertical(q,C,z,m,73.,-1)),('undefined cp',lambda:geometry(q,C,z,Rs,np.zeros(6)))]:
  try:fun();raise AssertionError(reason)
  except ValueError as ex:guards.append([reason,str(ex)])
 out=dict(checks=checks,worstAbsolute=worst,guards=guards,modelSha=sha((P/'model.py').read_bytes()),resultsSha=sha((P/'results.json').read_bytes()));(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(checks,worst,guards)
if __name__=='__main__':main()
