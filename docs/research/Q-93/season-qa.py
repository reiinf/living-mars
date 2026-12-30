"""Reconstruct independent annual ledgers directly from actual compact arrays."""
from pathlib import Path
import numpy as np,json,hashlib
import model as m,pack_series as pack
P=Path(__file__).parent
d=pack.verify();Y=d['columns'];n=18;F=m.q70.forcing(n,1374)
cl,il,cu,iu,frost,Tg,Tl,Tu,Ps,Pc,Pu,efl,efu,efcol,dep,Z,DL,DU=[Y[:,1+n*j:1+n*(j+1)] for j in range(18)]
W=np.array([v['w'] for v in F['grid']]);lat=np.array([v['lat'] for v in F['grid']]);g=F['noncondensables']['n']/F['noncondensables']['b'];sl=cl+il;su=cu+iu
ps=m.G*(sl+su);pi=m.G*su;pc=ps*cl/(cl+g*il);pu=pi*cu/(cu+g*iu);R=m.q70.RT*(cl+g*il)/sl;Ru=m.q70.RT*(cu+g*iu)/su
rhoL=pi/(R*Tl);rhoU=pi/(Ru*Tu);rhoDiff=(rhoU-rhoL)/np.maximum(rhoL,rhoU)
cap=np.column_stack((frost[:,lat>0]@W[lat>0],frost[:,lat<0]@W[lat<0]))*m.AREA/1e15
ld=np.longdouble;w=W.astype(ld);Ctotal=(cl.astype(ld)+cu.astype(ld)+frost.astype(ld))@w;Itotal=(il.astype(ld)+iu.astype(ld))@w
H=(sl.astype(ld)*m.CP*(Tl.astype(ld)-m.TR)+su.astype(ld)*m.CP*(Tu.astype(ld)-m.TR));Csoil=250*np.sqrt(F['yearDays']*86400/np.pi);Ug=Csoil*(Tg.astype(ld)-m.TR)+frost.astype(ld)*m.q70.hs(np.clip(Tg,85,200));E=(H+Ug)@w
net=F['dtSeconds']*(Y[:, -1]-Y[:, -2]);chrono=np.argsort(np.argsort(np.asarray(F['end'])));assert np.array_equal(d['Ls'][chrono],np.asarray(F['end']));err=np.diff(E[chrono])-net[chrono][1:]
x=frost>0
satp=np.exp(m.q70.log_sat(Tg[x]))
out=dict(modelSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),archiveManifestSha=hashlib.sha256((P/'adjusted-series-manifest.json').read_bytes()).hexdigest(),rows=len(Y),speciesCO2KgM2=float(np.max(abs(Ctotal-m.TOTAL))),inertKgM2=float(np.max(abs(Itotal-100*F['noncondensables']['b']/m.G))),pressureAbs=float(np.max(abs(Ps-ps))),partialSurfaceAbs=float(np.max(abs(Pc-pc))),partialUpperAbs=float(np.max(abs(Pu-pu))),globalPressureAbs=float(np.max(abs(d['globalPressurePa']-ps@W))),capAbsE15=float(np.max(abs(d['capE15']-cap))),maxDensityInversion=float(rhoDiff.max()),inversionsOver2e13=int(np.sum(rhoDiff>2.005e-13)),heightAbs=float(np.max(abs(Z-R*Tl/m.G*np.log(ps/pi)))),frostRelativeSaturation=float(np.max(abs(satp-pc[x])/pc[x])),annualEnergyReconstructionMaxJm2=float(np.max(abs(err))),annualEnergyReconstructionCumulativeJm2=float(np.sum(err)),minimumStocks=float(min(cl.min(),il.min(),cu.min(),iu.min(),frost.min())))
(P/'season-qa.json').write_text(json.dumps(out,indent=2));print(out)
