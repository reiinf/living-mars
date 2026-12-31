"""Continue the same archived finite controls through loss of warm liquid."""
from run import *
def main():
 p=P/'results.json';r=json.loads(p.read_text());prior={z['name']:z for z in r['runs']};runs=[]
 for name,new,dt in [('warm-3sol','warm-next2sol',900.),('warm-3sol-refined','warm-next2sol-refined',450.),('warm-fast-3sol','warm-fast-next2sol',900.)]:
  z=prior[name];sa,sb,ice=z['endA'],z['endB'],z['finalFrost'];a=m.Bank(*(sa[k]for k in ('d','w','U','V','C')));b=f.Receiver(sb['d'],sb['w'],sb['U'],sb['V']+ice/RI,sb['C'],ice);t=z['sleeve'];e=f.Sleeve(m.Tube(**t['tube']),t['fraction'],t['trap'],t['fast']);runs.append(dict(source=name,checkpoint='Q243-end',**sim(new,a,b,e,z['K'],2*SOL,dt)))
 r['runs']+=runs;p.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
