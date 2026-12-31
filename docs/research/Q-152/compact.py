from experiment import *
data=json.load(open(P/'results.json'));data['modelSHA']=sha(P/'model.py')
for row in data['cases']:
 for n,meta in enumerate(row['archives']):
  f=P/meta['file'];a=np.load(f,allow_pickle=False);keep={k:a[k]for k in a.files if not(n==0 and k in ('q0','s0','bank','bank0'))and not(n==1 and k.startswith('global')and row['accepted']!=1)}
  row['archives'][n]=arch(f.name,keep)
(P/'results.json').write_text(json.dumps(data,separators=(',',':'),allow_nan=False)+'\n')
