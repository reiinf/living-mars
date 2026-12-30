"""Independent actual partial-year reconstruction and physical support-bound."""
import model as m,pack_partial as pack
from pathlib import Path
import numpy as np,json,hashlib,re
P=Path(__file__).parent
d=pack.verify();Y=d['columns'];n=18;F=m.q70.forcing(n,1374)
cl,il,cu,iu,frost,Tg,Tl,Tu,Ps,Pc,Pu,efl,efu,efcol,dep,Z,DL,DU=[Y[:,1+n*j:1+n*(j+1)] for j in range(18)]
W=np.array([v['w'] for v in F['grid']]);g=F['noncondensables']['n']/F['noncondensables']['b'];sl=cl+il;su=cu+iu
ps=m.G*(sl+su);pi=m.G*su;pc=ps*cl/(cl+g*il);pu=pi*cu/(cu+g*iu);R=m.q70.RT*(cl+g*il)/sl;Ru=m.q70.RT*(cu+g*iu)/su
rhoL=pi/(R*Tl);rhoU=pi/(Ru*Tu);rhoDiff=(rhoU-rhoL)/np.maximum(rhoL,rhoU)
ld=np.longdouble;w=W.astype(ld);Ctotal=(cl.astype(ld)+cu.astype(ld)+frost.astype(ld))@w;Itotal=(il.astype(ld)+iu.astype(ld))@w
H=(sl.astype(ld)*m.CP*(Tl.astype(ld)-m.TR)+su.astype(ld)*m.CP*(Tu.astype(ld)-m.TR));Csoil=250*np.sqrt(F['yearDays']*86400/np.pi);Ug=Csoil*(Tg.astype(ld)-m.TR)+frost.astype(ld)*m.q70.hs(np.clip(Tg,85,200));E=(H+Ug)@w
assert np.array_equal(d['Ls'],np.asarray(F['end'])[:len(Y)])
net=F['dtSeconds']*(Y[:, -1]-Y[:, -2]);err=np.diff(E)-net[1:]
ice=frost>0;r=np.log(pc[ice])-m.q70.log_sat(Tg[ice])
x=json.loads((P/'failure-state.json').read_text());j=15;A=np.array(x['A']);U=np.array(x['U']);M=np.array(x['frost']);C=np.array(x['C']);T=np.array(x['T']);a=A[j:j+1]
s,ta,ps0,pi0,pc0,*_=m.vars(a,g)
up=C[j]*(200-m.TR)+M[j]*m.q70.hs(200)
rejected=re.search(r'U=([-0-9.e+]+), frost=([-0-9.e+]+), C=([-0-9.e+]+), Treturned=200, U85=([-0-9.e+]+), U200=([-0-9.e+]+)',x['reason']);vals=list(map(float,rejected.groups()))
assert vals[0]>vals[-1]
# Independent affinity from pressure integral derivative; exact current state.
c,i=a[0,0,:2];nn=c+g*i;ss=c+i;from scipy.integrate import quad
L=quad(np.log,float(pi0[0]),float(ps0[0]),epsabs=1e-10)[0]/(m.G*ss)
mut=m.q70.hg(ta[0,0])/ta[0,0]-m.CP*np.log(ta[0,0])+m.q70.RT*(np.log(c/nn)+L+nn/ss*(np.log(ps0[0])-L))
muice=m.q70.hs(T[j])/T[j]-(m.CP*np.log(T[j])-m.q70.RT*m.q70.log_sat(T[j])-m.q70.latent(T[j])/T[j])
aff=m.q70.hs(T[j])*(1/T[j]-1/ta[0,0])+mut-muice
out=dict(modelSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),phaseSha=hashlib.sha256((P/'phase.py').read_bytes()).hexdigest(),manifestSha=hashlib.sha256((P/'failure-series-manifest.json').read_bytes()).hexdigest(),rows=len(Y),firstLs=float(d['Ls'][0]),lastCompletedLs=float(d['Ls'][-1]),failureLs=x['Ls'],speciesCO2KgM2=float(np.max(abs(Ctotal-m.TOTAL))),inertKgM2=float(np.max(abs(Itotal-100*F['noncondensables']['b']/m.G))),pressureAbs=float(np.max(abs(Ps-ps))),partialSurfaceAbs=float(np.max(abs(Pc-pc))),partialUpperAbs=float(np.max(abs(Pu-pu))),maxDensityInversion=float(rhoDiff.max()),inversionsOver2e13=int(np.sum(rhoDiff>2.005e-13)),heightAbs=float(np.max(abs(Z-R*Tl/m.G*np.log(ps/pi)))),frostLogResidualMax=float(np.max(abs(r))),frostLogResidualMin=float(np.min(r)),annualEnergyReconstructionMaxJm2=float(np.max(abs(err))),energyReconstructionCumulativeJm2=float(np.sum(err)),lastAcceptedFailureRow=dict(lat=x['lat'][j],Tg=T[j],Ta=ta[0,0],frost=M[j],Pc=pc0[0],psat=float(np.exp(m.q70.log_sat(T[j]))),logResidual=float(np.log(pc0[0])-m.q70.log_sat(T[j])),roomToU200=float(up-U[j]),rejectedAboveU200=vals[0]-vals[-1],rejectedFrost=vals[1],independentOrientedSublimationAffinity=float(-aff)))
(P/'failure-qa.json').write_text(json.dumps(out,indent=2));print(out)
