"""Optional controlled parallel exact Q144 columns; sequential heat ledger unchanged."""
from concurrent.futures import ThreadPoolExecutor
import inspect,numpy as np
import extended as K

def flux_rows(Ts,T,q,N,S,record,alb,cloud):
 ids=np.flatnonzero(cloud);K.O.lib();K.O.q125()
 def f(i):return K.O.column_flux(float(Ts[i]),T[i],q[i],N[i],float(S[i]),float(S[i]/record[3]),float(alb[i]),source='compiled')
 # Columns share no state; retain deterministic index order for all updates.
 with ThreadPoolExecutor(max_workers=3) as pool:return dict(zip(ids,pool.map(f,ids)))
s=inspect.getsource(K.K.broadband_heat);old=" for i in np.flatnonzero(cloud):";assert s.count(old)==1;s=s.replace(old," values=flux_rows(Ts,a['T'],q,active,S,record,alb,cloud)\n for i in np.flatnonzero(cloud):");old="flux,meta=O.column_flux(float(Ts[i]),a['T'][i],q[i],active[i],float(S[i]),float(S[i]/record[3]),float(alb[i]),source='compiled')";assert s.count(old)==1;s=s.replace(old,"flux,meta=values[i]");ns=dict(K.K.broadband_heat.__globals__,flux_rows=flux_rows);exec(compile(s,'<Q156 parallel exact column source>','exec'),ns);fast=ns['broadband_heat']
