"""Coordinator independent check: all saved nominal seasonal columns and composition."""
import model as m,pack_series as pack,numpy as np,json,contextlib,io
f=m.q70.forcing(36,1374)
w=np.array([i['w'] for i in f['grid']]);lat=np.array([i['lat'] for i in f['grid']])
gamma=f['noncondensables']['n']/f['noncondensables']['b'];inert=100*f['noncondensables']['b']/m.G
with contextlib.redirect_stdout(io.StringIO()):z=pack.verify()
y=z['columns'];n=len(w)
c,i,ice,T,Ta,pt,pc,ef,dep=[y[:,1+n*j:1+n*(j+1)] for j in range(9)]
assert np.all(c>0) and np.all(i>0) and np.all(ice>=0)
wld=np.asarray(w,np.longdouble)
rc=float(np.max(abs(np.asarray(c+ice,np.longdouble)@wld-m.TOTAL)))
ri=float(np.max(abs(np.asarray(i,np.longdouble)@wld-inert)))
assert rc<1e-8 and ri<1e-10
pt2=m.G*(c+i);pc2=pt2*c/(c+gamma*i)
assert np.array_equal(pt2,pt) and np.array_equal(pc2,pc)
caps=np.column_stack((ice[:,lat>0]@w[lat>0],ice[:,lat<0]@w[lat<0]))*m.AREA/1e15
assert np.array_equal(caps,z['capE15']) and np.array_equal(pt@w,z['globalPressurePa'])
# Identical inert mass profile over every archived time slice is the model's structural diffusion limit.
assert np.array_equal(i,np.broadcast_to(i[0],i.shape))
frost=ice>1
r=float(np.max(abs(T[frost]-m.q70.tf(pc[frost]))))
assert r<1e-9
print(json.dumps(dict(samples=len(y),co2MassResidualKgM2=rc,inertMassResidualKgM2=ri,pressureBitwise=True,capBitwise=True,inertProfileBitwiseConstant=True,frostTemperatureResidualK=r,peakNorthE15=float(caps[:,0].max()),peakSouthE15=float(caps[:,1].max())),indent=2,allow_nan=False))
