#!/usr/bin/env python3
"""Pressure-supported polar RO diagnostics. No extrapolation or inferred 2m Ta."""
import csv,math,json,hashlib,tarfile,sys
from pathlib import Path
here=Path(__file__).resolve().parent
H=lambda b:hashlib.sha256(b).hexdigest()
M=json.loads((here/'ro-manifest.json').read_text())
def mean(x):return sum(x)/len(x)
def integrate(points,lo,hi):
 mass=total=sigma=0;known=True
 for a,b in zip(points,points[1:]):
  l,r=max(a[0],lo),min(b[0],hi)
  if r<=l:continue
  if b[0]<=a[0]:raise ValueError('pressure order')
  f,g=(l-a[0])/(b[0]-a[0]),(r-a[0])/(b[0]-a[0])
  mass+=r-l
  total+=(r-l)*(a[1]+(b[1]-a[1])*(f+g)/2)
  if a[2] is None or b[2] is None:known=False
  else:sigma+=(r-l)*(a[2]+(b[2]-a[2])*(f+g)/2)
 return {'coverage':mass/(hi-lo),'meanK':total/mass if mass else None,'formalCoherentTerrorK':sigma/mass if known and mass else None}
def tf(p):return 3182.48/(27.9546-math.log(p))
def one(m,data):
 if H(data)!=m['sha256'] or len(data)!=m['bytes']:raise ValueError('raw mismatch')
 rows=list(csv.reader(data.decode().strip().splitlines(),skipinitialspace=True))
 h=rows.pop(0)
 cyc=lambda a,b:abs((a-b+180)%360-180)
 if len(h)!=29 or h[2]!=m['utc'] or abs(float(h[7])-m['lat'])>.01 or cyc(float(h[9]),m['eastLon'])>.01 or cyc(float(h[13]),m['ls'])>.011 or abs(float(h[16])-m['psPa'])>.02 or abs(float(h[17])-m['sigmaPsPa'])>.02 or abs(float(h[20])-m['lt'])>.0011 or abs(float(h[21])-m['sza'])>.011 or len(rows)!=m['nRows']:raise ValueError('header mismatch')
 ps=m['psPa'];rr=[list(map(float,x)) for x in rows]
 if any(len(x)!=10 or not(90<=x[6]<=400 and x[4]>0) for x in rr):raise ValueError('bad profile')
 pts=[(x[4]/ps,x[6],x[7] if x[7]>=0 else None)for x in rr][::-1]
 if any(a[0]>=b[0] for a,b in zip(pts,pts[1:])):raise ValueError('nonmonotone')
 layers={key:integrate(pts,lo,hi) for key,lo,hi in [('lower',.5,1),('upper',0,.5),('near',.9,1)]}
 # lowest actual valid retrieval not extrapolated to surface. Lower point P/Ps
 # may be >1 within pressure uncertainty, keep observed and flag.
 lowest=rr[0];z=lowest[0]-m['radiusM']
 # official retrieval composition assumes standard Mars. Compare only bounded
 # frost temperature conditional on same observed total pressure, not measure ground.
 tf0=tf(.957*ps);tf6=tf((1-6*.043)*ps);tf8=tf((1-8*.043)*ps)
 return {'id':m['id'],'stratum':m['stratum'],'MY':m['MY'],'lat':m['lat'],'eastLon':m['eastLon'],'ls':m['ls'],'lt':m['lt'],'psPa':ps,'sigmaPsPa':m['sigmaPsPa'],'sza':m['sza'],'pointLow':{'pRatio':lowest[4]/ps,'zAboveRefSurfaceM':z,'T_K':lowest[6],'sigmaT_K':lowest[7] if lowest[7]>=0 else None},'layers':layers,'frostPointConditionalK':{'nominal957':tf0,'EF6':tf6,'EF8':tf8},'nearSupported':layers['near']['coverage']>=.8 and .95<=lowest[4]/ps<=1.05 and -100<=z<=1000}
out=[];bad=[]
with tarfile.open(here/'ro-samples.tar.gz','r:gz') as tar:
 for m in M['profiles']:
  try:out.append(one(m,tar.extractfile(m['id']).read()))
  except Exception as e:bad.append({'id':m['id'],'error':str(e)})
print(json.dumps({'scope':'MGS radio occultation; metadata-only stratified true polar-night point; no direct surface kinetic T or 2m wind; RO retrieval standard composition assumption','profiles':out,'rejects':bad,'archiveSHA256':H((here/'ro-samples.tar.gz').read_bytes())},indent=2))
