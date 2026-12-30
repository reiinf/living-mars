"""Coordinator independent check of actual asymmetric split archive."""
import model as m,pack_series as pack,numpy as np,json,contextlib,io
f=m.q70.forcing(18,1374)
w=np.array([i['w'] for i in f['grid']]);lat=np.array([i['lat'] for i in f['grid']]);gamma=f['noncondensables']['n']/f['noncondensables']['b'];inert=100*f['noncondensables']['b']/m.G
with contextlib.redirect_stdout(io.StringIO()):z=pack.verify()
y=z['columns'];n=len(w)
cl,il,cu,iu,ice,Ts,Tl,Tu,pt,pc,pu,efl,efu,efcol,dep,h,dl,du=[y[:,1+n*j:1+n*(j+1)] for j in range(18)]
wld=np.asarray(w,np.longdouble)
rc=float(np.max(abs(np.asarray(cl+cu+ice,np.longdouble)@wld-m.TOTAL)));ri=float(np.max(abs(np.asarray(il+iu,np.longdouble)@wld-inert)))
assert rc<1e-8 and ri<1e-8 and np.all(cl>=0) and np.all(cu>=0) and np.all(ice>=0)
ps=m.G*((cl+il)+(cu+iu));pi=m.G*(cu+iu)
pc2=ps*(1-gamma*il/(cl+gamma*il));pu2=pi*(1-gamma*iu/(cu+gamma*iu))
assert np.array_equal(ps,pt) and np.array_equal(pc2,pc) and np.array_equal(pu2,pu)
caps=np.column_stack((ice[:,lat>0]@w[lat>0],ice[:,lat<0]@w[lat<0]))*m.AREA/1e15
assert np.array_equal(caps,z['capE15']) and np.array_equal(pt@w,z['globalPressurePa'])
scale=m.q70.RT*(cl+gamma*il)*Tl/(m.G*(cl+il));h2=scale*np.log(ps/pi)
assert np.max(abs(h2-h))<1e-8
icy=ice>1;frost=float(np.max(abs(Ts[icy]-m.q70.tf(pc[icy]))))
assert frost<1e-8
print(json.dumps(dict(samples=len(y),co2MassResidualKgM2=rc,inertMassResidualKgM2=ri,pressureBitwise=True,capBitwise=True,interfaceMaxDifferenceM=float(np.max(abs(h2-h))),frostTResidualK=frost,peakNorthE15=float(caps[:,0].max()),peakSouthE15=float(caps[:,1].max())),indent=2,allow_nan=False))
