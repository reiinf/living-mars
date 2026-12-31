"""Independent actual Q129 archived band packets: finite large-request probe.
Not integrated in trajectory; demonstrates nontrivial partial certification.
"""
from model import *
def main():
 arrays={};results=[];rng=np.random.default_rng(20261231135)
 controls=[('north270',12,16,43200.),('south90',37,1,43200.)]
 for n in ('north270','south90','north337','north215','south142'):
  with np.load(D/'Q-129'/f'{n}.npz') as raw:
   for _ in range(5):controls.append((n,int(rng.integers(len(raw['states']))),int(rng.integers(N)),float(rng.uniform(60,43200))))
 for k,(n,i,j,h)in enumerate(controls):
  with np.load(D/'Q-129'/f'{n}.npz')as raw:row=raw['states'][i,j].copy()
  A=row[:8].reshape(2,4);B,s=proposal(A,h);arrays[str(k)]=np.stack((row,q.vec(B,row[8],row[9])));results.append(dict(case=n,row=i,band=j,h=h,**s))
  if k<2:assert s['mode']=='limited' and 0<s['fraction']<1
 # Domain block: only existing actual archive particle-bearing transfer into
 # a hot-gas receiver is tested on its archived H2 warm row, not artificial
 # extra stock. These two explicit partial cases show finite prefix, not just
 # an on/off switch. No data are used to initialize a seasonal trajectory.
 np.savez_compressed(P/'packet-controls.npz',**arrays);(P/'packet-controls.json').write_text(json.dumps(results,indent=2,allow_nan=False));print([(r['case'],r['row'],r['band'],r['proposed'],r['actual'],r['fraction'],r['entropy0'],r['certIntervals'])for r in results[:2]])
if __name__=='__main__':main()
