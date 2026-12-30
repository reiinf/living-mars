"""Coordinator independent mass/pressure inventory and latent calibration checks."""
import model as m,numpy as np,json
f=m.forcing(36,1374)
w=np.array([i['w'] for i in f['grid']]);lat=np.array([i['lat'] for i in f['grid']])
b,nin=(100*f['noncondensables'][k] for k in ('b','n'))
j=json.loads((m.P/'results.json').read_text());nom=j['runs'][0]
with np.load(m.P/'nominal-series.npz') as z:
 y=z['columns'];gas=y[:,1];ice=y[:,2:2+len(w)]
 stock=np.asarray(gas,np.longdouble)+np.asarray(ice,np.longdouble)@np.asarray(w,np.longdouble)
 mres=float(np.max(abs(stock-m.CO2TOTAL)))
 pressure=m.G*gas+b
 caps=np.column_stack((ice[:,lat>0]@w[lat>0],ice[:,lat<0]@w[lat<0]))*m.AREA/1e15
 assert mres<1e-8 and np.all(ice>=0) and np.all(gas>0)
 assert np.array_equal(pressure,z['globalPressurePa']) and np.array_equal(caps,z['capE15'])
 assert np.allclose([pressure.min(),pressure.max()],nom['globalPressureRangePa'],rtol=0,atol=1e-10)
 dT=1e-4;ds=[]
 for T in (130.,145.,167.,188.,195.,199.):
  numerical=m.RT*T*T*(m.log_sat(T+dT)-m.log_sat(T-dT))/(2*dT)
  ds.append(dict(T=T,L=float(m.latent(np.asarray(T))),relativeError=float(abs(numerical-m.latent(np.asarray(T)))/numerical)))
 assert max(x['relativeError'] for x in ds)<1e-8
 print(json.dumps(dict(samples=len(y),massMaxKgM2=mres,pressureRangePa=[float(pressure.min()),float(pressure.max())],northPeakE15=float(caps[:,0].max()),southPeakE15=float(caps[:,1].max()),latentDerivative=ds),indent=2,allow_nan=False))
