"""Area-weighted diagnostic from observed gridded MY26 snapshots, not gap-filled climatology."""
import argparse, json, hashlib, math, gzip, tarfile, io
from pathlib import Path
HERE=Path(__file__).resolve().parent
SOYS=tuple(sorted(set(range(14,669,28))|{135,163,168,381,382,383}))
ROOT='https://atmos.nmsu.edu/PDS/data/PDS4/mgs_tes_atmos_dust-ice/data_IR_Dust_Optical_Depth_Maps/MY26'
def raw(name,archive=None):
 return archive.extractfile('./'+name).read() if archive else (HERE/'pds'/name).read_bytes()
sha=lambda s:hashlib.sha256(s).hexdigest()
rad=math.pi/180
sin=lambda x:math.sin(x*rad)
# Area fraction of a cell's latitude interval in a band, multiplied by one 6° longitude cell.
def area(lat,lo,hi):
 a=max(-90,lat-1.5,lo);b=min(90,lat+1.5,hi)
 return (sin(b)-sin(a))/120 if b>a else 0
def quant(x,q):
 p=sorted(x); n=(len(p)-1)*q; a=math.floor(n); b=math.ceil(n);return p[a]+(p[b]-p[a])*(n-a)
def describe(rows,lo,hi):
 allWeight=(sin(hi)-sin(lo))/2
 weighted=[(r,area(r[1],lo,hi)) for r in rows if area(r[1],lo,hi)>0]
 valid=[(r,w) for r,w in weighted if r[2]>0 and r[4]>=.8 and min(r[5],r[6],r[8],r[9])>=0]
 A=sum(w for _,w in valid);coverage=A/allWeight
 def m(i):return round(sum(w*r[i] for r,w in valid)/A,6) if A else None
 return {'knownCellCount':len(valid),'observedAreaFraction':round(coverage,6),'tau93localMean':m(8),'tau93at610Mean':m(5),
   'reportedTau93localUNCMean':m(9),'tau93localQuantilesCell':[round(quant([r[8] for r,w in valid],q),6) for q in [.1,.5,.9]] if valid else None,
   'usableMeanTauVisLocal':round(2.6*m(8),6) if coverage>=.5 else None}
def main(archive=None):
 maps=[];files={}
 for sol in SOYS:
  stem=f'TES_CDODMAP_IR_MY26_SOY{sol:03}'
  b=raw(stem+'.dat',archive);txt=raw(stem+'.txt',archive);files[stem+'.dat']=sha(b);files[stem+'.txt']=sha(txt)
  assert b.startswith(b'LON LAT CDODNUM CDODTW CDODREL CDOD610 CDOD610UNC CDOD610RMSD CDODTOT CDODTOTUNC')
  lines=b.decode('ascii').splitlines();rows=[tuple(map(float,r.split())) for r in lines[1:] if r.strip()]
  assert len(rows)==3600 and len({(r[0],r[1]) for r in rows})==3600 and all(len(r)==10 for r in rows)
  assert abs(sum(area(r[1],-90,90) for r in rows)-1)<1e-12
  a,btime,my,sn,ls=txt.decode('ascii').splitlines()[1].split();assert int(my)==26 and int(sn)==sol
  bands=[describe(rows,lo,lo+5) for lo in range(-90,90,5)]
  local=[r for r in rows if r[2]>0 and r[4]>=.8 and r[8]>=0 and r[9]>=0]
  maps.append({'my':26,'sol':sol,'ls':float(ls),'startUTC':a,'stopUTC':btime,'global':describe(rows,-90,90),'bands':bands,
   'northernHeldOutLatBand65to75':describe(rows,65,75)})
 label='TES_CDODMAP_IR_MY26_SOY168.xml';files[label]=sha(raw(label,archive))
 return {'schema':1,'source':ROOT,'datasetDOI':'10.17189/kwez-jq47','description':'MY26 fixed 28-sol spacing, plus extra spring/summer 135/163/168 (not RO times), and Ls185 bracket 381/382/383 chosen after published RO metadata correction, before temperature fits. Observed cells only; no polar gap fill. τ93 local absorption at 9.3 μm converted to approximate visible extinction ×2.6, not gray LW. Missing or area coverage <0.5 => null forcing. Uncertainty field weighted mean of reported cell values (correlated, not propagated standard error).','latBandEdges':list(range(-90,91,5)),'filesSHA256':files,'maps':maps}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--archive');args=p.parse_args()
 if args.archive:
  with tarfile.open(args.archive) as z:d=main(z)
 else:d=main()
 print(json.dumps(d,indent=2,ensure_ascii=False))
