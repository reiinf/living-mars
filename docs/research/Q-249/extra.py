"""Independent zero-capture and actual Q208 lag/fast policy comparisons."""
from run import *
def main():
 p=P/'results.json';data=json.loads(p.read_text());r=json.loads((D/'Q-237/results.json').read_text());rr={z['name']:z for z in r['runs']};runs=[]
 cfg=[('mineral','mineral-lag',0.,False,1.,600.,SOL+600),('mineral','mineral-fast',0.,True,1.,600.,SOL+600),('none-small','none-lag',0.,False,1.,600.,SOL+600),('full','cold-inaccessible',0.,False,0.,600.,SOL+600),('warm-lag','warm-inaccessible',0.,False,0.,900.,5*SOL+600)]
 for key,name,alpha,fast,trap,dt,duration in cfg:
  z=rr[key];a,b,e=get(z,alpha,fast,trap);runs.append(dict(source=key,checkpoint='Q237-start',**sim(name,a,b,e,z['K'],duration,dt)))
 data['runs']+=runs;p.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
