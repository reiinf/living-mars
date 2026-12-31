"""Independent actual series reconstruction in physical units, no solver rerun."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
import model as m
P=Path(__file__).parent
spec=importlib.util.spec_from_file_location('pack',P/'pack-series.py');pack=importlib.util.module_from_spec(spec);spec.loader.exec_module(pack)
d=pack.verify();Y=d['columns'];n=18;F=m.q70.forcing(n,1374)
cl,il,cu,iu,frost,Tg,Tl,Tu,Ps,Pc,Pu,efl,efu,efcol,dep,Z,DL,DU=[Y[:,1+n*j:1+n*(j+1)] for j in range(18)]
W=np.array([v['w'] for v in F['grid']]);lat=np.array([v['lat'] for v in F['grid']]);g=F['noncondensables']['n']/F['noncondensables']['b'];sl=cl+il;su=cu+iu
ps=m.G*(sl+su);pi=m.G*su;pc=ps*cl/(cl+g*il);pu=pi*cu/(cu+g*iu);R=m.q70.RT*(cl+g*il)/sl;Ru=m.q70.RT*(cu+g*iu)/su
rhoL=pi/(R*Tl);rhoU=pi/(Ru*Tu);rhoDiff=(rhoU-rhoL)/np.maximum(rhoL,rhoU)
cap=np.column_stack((frost[:,lat>0]@W[lat>0],frost[:,lat<0]@W[lat<0]))*m.AREA/1e15
ld=np.longdouble;w=W.astype(ld);Ctotal=(cl.astype(ld)+cu.astype(ld)+frost.astype(ld))@w;Itotal=(il.astype(ld)+iu.astype(ld))@w
H=(sl.astype(ld)*m.CP*(Tl.astype(ld)-m.TR)+su.astype(ld)*m.CP*(Tu.astype(ld)-m.TR));Csoil=250*np.sqrt(F['yearDays']*86400/np.pi);Ug=Csoil*(Tg.astype(ld)-m.TR)+frost.astype(ld)*m.q70.hs(np.clip(Tg,85,200));E=(H+Ug)@w
net=F['dtSeconds']*(Y[:, -1]-Y[:, -2]);man=json.loads((P/'season-series-manifest.json').read_text());mode=man['mode']
chrono=np.argsort(np.argsort(np.asarray(F['end']))) if mode=='complete' else np.arange(len(Y))
assert np.array_equal(d['Ls'][chrono],np.asarray(F['end'])[:len(Y)])
err=np.diff(E[chrono])-net[chrono][1:]
ice=frost>0;r=np.log(pc[ice])-m.q70.log_sat(Tg[ice])
out=dict(modelSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),phaseSha=hashlib.sha256((P/'phase.py').read_bytes()).hexdigest(),manifestSha=hashlib.sha256((P/'season-series-manifest.json').read_bytes()).hexdigest(),mode=mode,rows=len(Y),firstLs=float(d['Ls'][chrono][0]),lastCompletedLs=float(d['Ls'][chrono][-1]),speciesCO2KgM2=float(np.max(abs(Ctotal-m.TOTAL))),inertKgM2=float(np.max(abs(Itotal-100*F['noncondensables']['b']/m.G))),pressureAbs=float(np.max(abs(Ps-ps))),partialSurfaceAbs=float(np.max(abs(Pc-pc))),partialUpperAbs=float(np.max(abs(Pu-pu))),maxDensityInversion=float(rhoDiff.max()),inversionsOver2e13=int(np.sum(rhoDiff>2.005e-13)),heightAbs=float(np.max(abs(Z-R*Tl/m.G*np.log(ps/pi)))),frostLogResidualMax=float(np.max(abs(r))),frostLogResidualMin=float(np.min(r)),annualEnergyReconstructionMaxJm2=float(np.max(abs(err))),energyReconstructionCumulativeJm2=float(np.sum(err)),minimumStocks=float(min(cl.min(),il.min(),cu.min(),iu.min(),frost.min())),frostTemperatureRange=[float(Tg[ice].min()),float(Tg[ice].max())],gasTemperatureRange=[float(min(Tl.min(),Tu.min())),float(max(Tl.max(),Tu.max()))],globalPressureRangePa=[float((ps@W).min()),float((ps@W).max())],partialCapPeaks=[dict(massE15=float(cap[:,k].max()),Ls=float(d['Ls'][cap[:,k].argmax()]))for k in range(2)])
if mode=='complete':out.update(globalPressureArchiveAbs=float(np.max(abs(d['globalPressurePa']-ps@W))),capArchiveAbs=float(np.max(abs(d['capE15']-cap))))
assert max(out['speciesCO2KgM2'],out['inertKgM2'])<1e-8 and out['annualEnergyReconstructionMaxJm2']<1e-4 and out['inversionsOver2e13']==0
assert out['minimumStocks']>=0 and 85<=out['frostTemperatureRange'][0]<=out['frostTemperatureRange'][1]<=200
(P/'season-qa.json').write_text(json.dumps(out,indent=2));print(out)
