"""Re-run exact equilibrium controls after roundoff identity correction.
Final run.py already includes this corrected model, so this is optional
for full reproduction; retained for transparent development QA.
"""
from run import *
def main():
 p=P/'results.json';data=json.loads(p.read_text());r=json.loads((D/'Q-237/results.json').read_text());rr={z['name']:z for z in r['runs']};bs=json.loads((D/'Q-243/bounds.json').read_text());runs=[]
 for seed in (0.,rr['full']['capacity']*.5):
  a,b,e=eq_split(rr,bs,seed);name='equilibrium-'+str(bool(seed)).lower();old=next(z for z in data['runs']if z['name']==name)
  for file in old['files']:(P/file['name']).unlink()
  new=dict(source='exact mixed finite Q243 equilibrium repartition, no extra mass/U',checkpoint='control',**sim(name,a,b,e,rr['full']['K'],SOL,600.));data['runs'][data['runs'].index(old)]=new
 data['developmentRoundoffCorrection']='Joint P/T/x numerical identity; original exact-equilibrium root residual failed at rounding level; final source is corrected.';p.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
