"""Independent conservation audit of radiation, native/forced contact and heldout records."""
import model as x
import json,numpy as np,math
P=x.P;D=x.D
j=json.load(open(P/'audit.json'));rj=json.load(open(P/'replay.json'));nj=json.load(open(P/'native.json'))
rows,_=x.frames();n=0;worst=0.;worstRad=0.;worstEscrow=0.
def ck(v):
 global n
 assert v
 n+=1
c={k:i for i,k in enumerate(j['keys'])};source=json.load(open(D/'Q-208/results-mineral.json'))['source'];cap=np.array(source['cap']);z=float(np.load(D/'Q-188/large_hot.npz')['z'][0]);G=x.G
# independent full-system thermal book from conserved q8 and accepted S,y,T.
for case,rr in rows.items():
 f=P/j['traces'][case]['archive'];ck(x.sha(f)==j['traces'][case]['sha']);aa=np.load(f);data=aa['rows'];ini=aa['initial'];last=ini;cum=0.;W0=data[0,c['surfaceW']]+data[0,c['airW']]
 for r,a in zip(rr,data):
  Q,S,TD,y,T=r['state'];M=Q[:,:,0];KE=.5*float(np.sum(Q[:,:,1:4]**2/M[:,:,None]));E=np.array([float(cap@T)if len(T) else 0.,float(S[0,2]),float(S[0,1]),float(y[2]),float(np.sum(Q[:,:,4]))-KE,KE,G*z*float(np.sum(M)+S[0,0]+y[0]+y[1])])
  ck(max(abs(E-a[14:21]))<3e-7);ck(max(abs(E-last-a[21:28]))<3e-7)
  cum+=a[c['TOA']];res=abs(sum(E-ini)-cum);worst=max(worst,res);ck(res<5e-5)
  rad=abs(a[c['ASR']]-a[c['OLR']]-(a[c['radLower']]+a[c['radUpper']]+a[c['radGround']]+a[c['oldConductive']]))
  worstRad=max(worstRad,rad);ck(rad<2e-6)
  ck(abs(a[c['surfaceExt']]-a[c['radGround']]-a[c['oldConductive']])<1e-8)
  ck(abs(a[c['TOA']]-r['toa'])<2e-6)
  ck(abs(a[c['surfaceW']]+a[c['airW']]-W0)<1e-10)
  ck(abs(a[c['dsurface']]-(a[c['surfaceExt']]+a[c['groundH']]-a[c['soilFlux']]-a[c['poreHeat']]))<3e-6)
  ck(abs(a[c['dairNoKE']]+a[c['dairKE']]+a[c['dgeo']]-(a[c['TOA']]-a[c['surfaceExt']]-a[c['groundH']]))<3e-5)
  ck(abs(a[c['sourceOut']]+a[c['dsource']])<1e-8)
  ck(abs(a[c['sourceOut']]-(float(r['sourceF'][0])if len(r['sourceF'])else 0.))<1e-6)
  last=E
# Atmospheric energy escrow in prescribed replay is exact driver's atmospheric
# total (plus separate surface geopotential); never a temperature prediction.
audit={k:np.load(P/v['archive'])['rows']for k,v in j['traces'].items()}
for r in rj['runs']:
 f=P/r['archive'];ck(x.sha(f)==r['sha']);a=np.load(f);ar=a['rows'];E0,W0,air0,Wair0=a['initial'];driver=audit[r['driver']][:len(ar)]
 cumTOA=np.cumsum(driver[:,c['TOA']]);cumExt=np.cumsum(driver[:,c['surfaceExt']]+driver[:,c['groundH']]);cumW=np.cumsum(driver[:,c['groundW']])
 expect=air0+cumTOA-cumExt-G*z*cumW;er=max(abs(expect-ar[:,6]));worstEscrow=max(worstEscrow,er);ck(er<3e-5)
 ck(max(abs(Wair0-cumW-ar[:,7]))<1e-12);ck(max(abs(ar[:,3]+ar[:,7]+.0-(W0-1.9841270008621505)))<1e-10)
 ck(max(abs(ar[:,10]))<5e-5);ck(np.all(ar[:,1]<x.q.TM));ck(np.all(ar[:,7]>=0));ck(np.all(ar[:,6]>0))
 # Driver forcing is identical finite packet sequence, no actual target
 # temperature used in heldout simulation.
 ck(np.array_equal(ar[:,0],driver[:,0]))
for r in nj:
 f=P/r['archive'];ck(x.sha(f)==r['sha']);ar=np.load(f)['rows'];ini=np.load(f)['initial'];cum=np.cumsum(ar[:,3])
 ck(max(abs(np.sum(ar[:,10:17]-ini,axis=1)-cum))<3e-5);ck(max(abs(ar[:,4]-ar[:,5]-ar[:,3]))<2e-6)
 ck(max(abs(np.diff(np.r_[ini[0],ar[:,10]])+ar[:,8]))<2e-7);ck(max(abs(np.diff(np.r_[ini[3],ar[:,13]])-ar[:,9]))<2e-7)
 ck(max(ar[:,1])<x.q.TM and max(ar[:,2])<x.q.TM);ck(r['k']==.037)
for lab,v in j['matched'].items():
 ck(abs(sum(v['partitionFraction'])-1)<1e-10)
 ck(abs(v['extraASR']-v['extraOLR']-v['extraTOA'])<1e-7)
 ck(abs(v['extraRetained']-sum(v[k]for k in ('extraDry','extraSurface','extraPore','extraAirNoKE','extraAirKE','extraGeo')))<1e-5)
 ck(abs(v['sourceOut']-v['extraDry']-v['extraSoilToSurface'])<1e-5)
ap=json.load(open(P/'airparts.json'))
for lab,rr in ap['matched'].items():
 z=ap['endpoints'][lab];b=ap['endpoints']['none'];d=np.array(z['dryMass'])*x.p.cp*np.array(z['T'])-np.array(b['dryMass'])*x.p.cp*np.array(b['T'])
 ck(max(abs(d-rr['drySensible']))<1e-6);ck(abs(rr['atmosphericThermalTotal']-j['matched'][lab]['extraAirNoKE'])<1e-5)
 ck(abs(rr['drySensibleTotal']+rr['waterEnthalpyTotal']-rr['atmosphericThermalTotal'])<1e-6)
for lab,z in ap['endpoints'].items():
 v=ap['wholeDryColumnControls'][lab];ck(abs(sum(z['dryMass'])*x.p.cp-v['dryCapacity_JperK'])<1e-7)
 ck(abs(np.dot(np.array(z['dryMass'])*x.p.cp,273.15-np.array(z['T']))-v['dryOnlyHeatTo273p15'])<1e-6)
out=dict(checks=n,maxFullArchiveEnergyResidual=worst,maxRadiativeSplitResidual=worstRad,maxPrescribedEscrowResidual=worstEscrow)
json.dump(out,open(P/'verification.json','w'),indent=2);print(out)
