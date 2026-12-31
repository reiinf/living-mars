"""Independent scalar optical replay of archived final macro stage per case."""
from verify import *
import verify as v
if __name__=='__main__':
 results=[]
 for f in sys.argv[1:]:
  results.extend(json.loads(Path(f).read_text())['cases'])
 for c in results:
  h=np.load(P/(c['name']+'-opt.npz'));T=h['T'];pr=h['gasPr'];NN=h['gasN'];k=10**RegularGridInterpolator((A.q89.TT,np.log(A.q89.PP)),A.q89.K)(np.column_stack((T.ravel(),np.log(pr.ravel()))));gt=np.column_stack((NN.ravel()[:,None]*k,np.zeros((2*len(T),len(base.q119.OUT)+1)))).reshape(len(T),2,-1)
  M=np.zeros((len(T),2,37,3));ids=h['rowIds'].astype(int);M[ids[:,0],ids[:,1]]=h['rows'];dt=c['dt'];lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
  for i in range(len(T)):
   vals=scalar_flux(h['Ts'][i],T[i],gt[i],M[i],h['S'][i],h['mu'][i],alb[i]);keys=['gl','al','OLR','sw','cloudSW','reflect']
   for val,key in zip(vals,keys):close(val,h['OLR'][i]/dt if key=='OLR' else h[key][i],tol=1e-9,scale=1.)
  ck(h['budgetUsed']<=S.BUDGET+1e-18);print(c['name'],v.count,v.worst)
 print('PASS',v.count)
