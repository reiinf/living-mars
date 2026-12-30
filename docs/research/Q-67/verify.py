"""Independent archived sphere mass and actual hydrostatic U+G/pressure-work reconstruction."""
import json,math,hashlib,importlib.util,sys
from pathlib import Path
import numpy as np
from scipy.integrate import quad
P=Path(__file__).parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
th=load('q67_verify_th',P.parent/'Q-45/thermo/thermo.py')
R=json.loads((P/'results.json').read_text());snap=json.loads((P.parent/'Q-59/snapshot.json').read_text())
p=th.Parameters(R=8.31446261815324/(snap['dryMeanMolarMass']/1000),Tmax=310.);g=3.71;tm=th.TM;Cs=40000.;Cd=200000.
worst={};count=0
def check(name,x,tol):
 global count
 count+=1;x=float(x);worst[name]=max(x,worst.get(name,0.));assert x<=tol,(name,x,tol)
def rel(x,y):return abs(x-y)/max(abs(y),1.)
def book(q,s,T,zt,x,suffix):
 dry=q[:,:,0]-q[:,:,5];V=q[:,:,6];L=q[:,:,7];I=q[:,:,5]-V-L
 H=p.cp*dry*T+V*th.phase_enthalpy(T,'vapour',p)+I*th.phase_enthalpy(np.minimum(T,tm),'ice',p)+L*th.phase_enthalpy(np.maximum(T,tm),'liquid',p)
 check('phase exact H J/m2',np.max(abs(H-q[:,:,4])),2e-5)
 check('phase nonnegative',max(0.,-float(min(V.min(),I.min(),L.min()))),1e-12)
 # Hydrostatic pressure quadrature, independently derived from ideal gas specific volumes.
 Pb=g*np.cumsum(q[:,:,0][:,::-1],axis=1)[:,::-1];Pt=np.column_stack((Pb[:,1],np.zeros(len(q))))
 ai=(p.R*dry+p.Rv*V)*T;scale=ai/(g*q[:,:,0]);zi=scale[:,0]*np.log(Pb[:,0]/Pb[:,1])
 pv=Pb*p.Rv*V/(p.R*dry+p.Rv*V)
 es=np.where(T<=tm,th.psat(np.minimum(T,tm),'ice'),th.psat(np.maximum(T,tm),'liquid'))
 check('saturation upper excess Pa',max(0.,np.max(pv-es)),1e-6)
 cond=I+L>1e-8
 if np.any(cond):check('mixed saturation equality Pa',np.max(abs(pv[cond]-es[cond])),1e-6)
 # Independently integrate by closed mass-pressure mean formula and numeric
 # pressure quadrature at predetermined first and last cells in each case.
 U=q[:,:,4]-ai
 mean=np.column_stack((scale[:,0]*(1-Pb[:,1]/(Pb[:,0]-Pb[:,1])*np.log(Pb[:,0]/Pb[:,1])),zi+scale[:,1]))
 G=g*q[:,:,0]*mean
 for name,y in [('Pb',Pb),('Pt',Pt),('pressure_integral',ai),('scale',scale),('z_interface',zi),('z_mean',mean),('U',U),('G',G),('E',U+G),('pv',pv)]:
  tol=2e-6 if name in ('pressure_integral','U','G','E') else 1e-8
  check('exact geometry '+name,np.max(abs(x[name+suffix]-y)),tol)
 for i in sorted(set((0,len(q)-1))):
  for j in (0,1):
   zb=0. if j==0 else zi[i]
   a=Pt[i,j]/Pb[i,j]
   # dP/g is mass; gravitational integrand g*z dm = z dP.
   integ=Pb[i,j]*quad(lambda u:zb-scale[i,j]*math.log(u),a,1.,epsabs=1e-8,epsrel=1e-12)[0]
   check('quadrature G J/m2',abs(integ-G[i,j]),2e-5)
 d=dry.sum(axis=1);w=q[:,:,5].sum(axis=1)+s[:,0]
 E=(U+G).sum(axis=1)+s[:,1]+s[:,2]+g*zt*(d+w)
 direct=q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+g*zt*(d+w)
 check('U+G telescope J/m2',np.max(abs(direct-E)),2e-6)
 return d,w,E,pbzi(Pb,zi)
def pbzi(Pb,zi):return Pb[:,1]*zi
for f,h in R['inputs'].items():check('input hash',int(hashlib.sha256((P.parent/f).read_bytes()).hexdigest()!=h),0)
for f,h in R['codeSha256'].items():check('own code hash',int(hashlib.sha256((P/f).read_bytes()).hexdigest()!=h),0)
archive=P/R['spatialArchive']['file'];check('NPZ SHA256',int(hashlib.sha256(archive.read_bytes()).hexdigest()!=R['spatialArchive']['sha256']),0)
npz=np.load(archive,allow_pickle=False);seen=set()
for k,c in enumerate(R['cases']):
 n=c['n'];inds=c['indices']
 with np.load(P.parent/f'Q-53/mesh-{n}.npz') as raw,np.load(P.parent/f'Q-59/terrain-{n}.npz') as terr:
  A=raw['meshArea'][inds];W0=raw['coefficientPerExactCellArea'][inds]*1600*.5*c['wfrac']
  D=terr['dryMassKgM2'][0 if c['scenario']=='cold' else 1][inds] if c['terrain'] else np.full(len(inds),snap['pressurePa']/g)
  zt=terr['elevationMean'][inds];unknown=raw['validSupportFraction'][inds]==0
 x={}
 for name,v in c['spatial'].items():
  key=v['key'];seen.add(key);x[name]=npz[key]
  check('spatial hash',int(hashlib.sha256(x[name].tobytes()).hexdigest()!=v['rawSha256']),0)
  check('spatial shape/dtype',int(list(x[name].shape)!=v['shape'] or x[name].dtype.str!=v['dtype']),0)
 q,s,q0,s0,T,Ts,Td=[x[name] for name in ('q','s','q0','s0','T','Ts','Td')]
 a0=book(q0,s0,x['T0'],zt,x,'0');a1=book(q,s,T,zt,x,'')
 check('initial terrain dry kg/m2',max(abs(a0[0]-D)),1e-10)
 check('initial GRS bank kg/m2',max(abs(a0[1]-W0)),1e-10)
 for name,v0,v in zip(('dry','water'),a0[:2],a1[:2]):
  check('global '+name,rel(A@v,A@v0),2e-13)
  check('cell '+name,max(abs(v-v0)),1e-9)
 check('global initial E',rel(A@a0[2],c['initialPhysicalBookJ']),1e-13)
 e=float(A@(a1[2]-a0[2]))
 if c['legacy']:
  check('legacy surplus equals fall heat',abs(e-c['flows']['fall_gpe'])/max(abs(c['flows']['fall_gpe']),abs(c['initialPhysicalBookJ'])*1e-6,1.),2e-6)
  check('legacy fixed book closes J/m2',c['legacyFixedMaxAbsResidual'][2],1e-4)
 else:
  check('global physical energy',rel(A@a1[2],A@a0[2]),1e-13)
  check('cell physical energy J/m2',max(abs(a1[2]-a0[2])),1e-4)
  check('moving interface work/phi identity',rel(A@(a1[3]-a0[3]),c['flows']['interface_work']+c['flows']['interface_mass_phi']),1e-6)
 check('unknown local water kg/m2',max(abs(a1[1][unknown])) if np.any(unknown) else 0.,0.)
 # Independent surface phase state, including pure-water triple lever.
 ei=Cs*tm+s[:,0]*th.phase_enthalpy(tm,'ice',p);el=Cs*tm+s[:,0]*th.phase_enthalpy(tm,'liquid',p)
 Ls=np.where(Ts>tm,s[:,0],np.where(Ts<tm,0.,np.divide((s[:,1]-ei)*s[:,0],el-ei,out=np.zeros(len(Ts)),where=el>ei)))
 Hs=Cs*Ts+Ls*th.phase_enthalpy(np.maximum(Ts,tm),'liquid',p)+(s[:,0]-Ls)*th.phase_enthalpy(np.minimum(Ts,tm),'ice',p)
 check('surface phase E J/m2',np.max(abs(Hs-s[:,1])),2e-6)
 check('deep E J/m2',np.max(abs(Cd*Td-s[:,2])),2e-6)
 check('surface flow budget',rel(A@s[:,0],A@s0[:,0]-c['flows']['evaporated']+c['flows']['deposited']+c['flows']['ice_settled']+c['flows']['liquid_settled']),1e-13)
 if c['archivedQ65Case'] is not None:
  j=c['archivedQ65Case']
  with np.load(P.parent/'Q-65/spatial.npz',allow_pickle=False) as old:
   check('Q65 exact q0',int(not np.array_equal(q0,old[f'case{j}_q0'][inds])),0)
   check('Q65 exact s0',int(not np.array_equal(s0,old[f'case{j}_s0'][inds,0,:])),0)
   qo=old[f'case{j}_q'][inds];so=old[f'case{j}_s'][inds]
   # H is hydrostatic relative energy, regardless of earlier fixed-column interpretation.
   Dold=(qo[:,:,0]-qo[:,:,5]).sum(axis=1);Wold=qo[:,:,5].sum(axis=1)+so[:,0]
   Eold=qo[:,:,4].sum(axis=1)+so[:,1]+so[:,2]+g*zt*(Dold+Wold)
   check('Q65 old physical book reinterpreted',rel(A@Eold,c['legacyReinterpretation']['finalPhysicalJ']),1e-13)
for i,j in [(3,4),(5,6),(5,7),(0,9)]:
 for f in ('q0','s0'):
  check('matched paired initial exact',int(not np.array_equal(npz[f'case{i}_{f}'],npz[f'case{j}_{f}'])),0)
check('all archived arrays',int(seen!=set(npz.files)),0)
pulse=R['pulse'];check('pulse net H J/m2',abs(pulse['dH']),1e-6);check('pulse net water',abs(pulse['dWater']),1e-10);check('pulse net dry',abs(pulse['dDry']),1e-9)
check('pulse upper pressure mass',abs((pulse['finalPb'][1]-pulse['initialPb'][1])-g*pulse['transferKgM2']),1e-9)
print(json.dumps(dict(assertions=count,maxErrors=worst),indent=2))
