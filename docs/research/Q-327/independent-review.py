#!/usr/bin/env python3
"""Independent Q327 cross-check of the frozen daily-product comparison. No fit or network.
Run: python independent-review.py fig1_left_panel_data.csv
Verifies each frozen input hash. Results are descriptive, not an instrument confidence interval.
"""
import argparse,csv,math,statistics as st,hashlib
from pathlib import Path
from collections import defaultdict
cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('author_daily_csv',type=Path);args=cli.parse_args()
D=Path(__file__).resolve().parent
expected='04e9d208dc729788cba7f834ece981c63271698c7e7f7735fff026b67860dd17'
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(D/'PREREG.sha256')==expected
for row in (D/'PREREG.sha256').read_text().splitlines():
 h,n=row.split();assert sha(D/n)==h
p=args.author_daily_csv;assert sha(p)=='94fbb6fe975c10a974842c58ca159eb886745b3f8baf736d7fda43fb9209ad94'
PP=[tuple(map(float,r)) for r in list(csv.reader(open(D/'prediction.csv')))[1:]];assert len(PP)==360
def interp(L,j):
 i=math.floor(L-.5); f=L-.5-i
 return PP[i%360][j]*(1-f)+PP[(i+1)%360][j]*f
bins=defaultdict(list);N=0;Ls=[];M=0
for r in csv.DictReader(open(p)):
 try: x,y=float(r['Ls (InSight)']),float(r['Sol-averaged pressure (InSight)'])
 except ValueError: continue
 if math.isfinite(x) and math.isfinite(y) and 0<=x<360 and y>0:
  if Ls: assert x>Ls[-1]
  Ls.append(x);N+=1; bins[int(x)].append((y,interp(x,1),interp(x,2),interp(x,3)))
ids=[];vals=[]
for k in range(36):
 cells=[bins[i] for i in range(10*k,10*k+10) if i in bins];nn=sum(map(len,cells))
 if len(cells)>=8 and nn>=10:
  ids.append(k); M+=nn
  vals.append([st.fmean(st.median(row[j] for row in cell) for cell in cells)for j in range(4)])
miss={k for k in range(36) if k not in ids}
assert not any(all((j+k)%36 in miss for k in range(3)) for j in range(36))
V=list(map(list,zip(*vals)));y=V[0];jmin=lambda a:ids[a.index(min(a))]*10+5
dist=lambda a,b:abs((a-b+180)%360-180)
extent=lambda a:100*(max(a)-min(a))/st.fmean(a)
q=lambda a:[z/st.fmean(a) for z in a]
rms=lambda a,b:math.sqrt(st.fmean((x-y)**2 for x,y in zip(a,b)))
f=[1]*len(y);my=st.fmean(y);den=math.sqrt(sum((a-my)**2 for a in y))
eps=24.; lo=(max(y)-min(y)-2*eps)/(my+eps)*100.; hi=(max(y)-min(y)+2*eps)/(my-eps)*100.; minLs=[10*k+5 for k,v in zip(ids,y) if v-eps<=min(y)+eps]
print('all rows',N,'included rows',M,'n1degree',len(bins),'n10degree',len(ids),'missing centers',sorted(10*x+5 for x in miss),'min,max gaps',min(b-a for a,b in zip(Ls,Ls[1:])),max(b-a for a,b in zip(Ls,Ls[1:])),'mean Pa',my,'obs common range',extent(y),'observed min center Ls',jmin(y),'obs possible min center',minLs,'stress range',lo,hi,'null RMSE',rms(q(y),f))
# conservative interval check for the rms benefit: extrema of linear functional of raw vector divided by aggregate mean.
def mseImprovementBounds(candidate,control):
 a=q(candidate);c=q(control);d=[2*(x-z) for x,z in zip(a,c)]
 ext=[]
 # For (sum(d_i P_i)/sum(P_i)) extreme at ordered threshold vertices, no independence assumption beyond interval.
 perm=sorted(range(len(d)),key=d.__getitem__)
 base=st.fmean(z*z-x*x for x,z in zip(a,c))
 for sign in (-1,1):
  ty=[x+eps*sign for x in y]
  for count in range(len(d)+1):
   if count: ty[perm[count-1]]-=2*eps*sign
   ext.append(base+sum(u*v for u,v in zip(d,ty))/sum(ty))
 return min(ext),max(ext)
for label,i,control in [('dynamic',1,V[3]),('fixed',2,f)]:
 a=V[i];r=st.correlation(a,y); ratio=eps*math.sqrt(len(y))/den;ang=math.asin(ratio) if ratio<1 else math.pi;corrwide=[math.cos(min(math.pi,math.acos(r)+ang)),math.cos(max(0,math.acos(r)-ang))]
 assert all((k+d)%36 in ids for k in [(jmin(y)-5)//10,(jmin(a)-5)//10] for d in (-1,1))
 print(label,'pressure mean',st.fmean(a),'bias',st.fmean(a)-my,'range%',extent(a),'LsMin',jmin(a),'phase diff',dist(jmin(a),jmin(y)),'r',r,'nominal RMSE',rms(q(a),q(y)),'baseline altitude or flat',rms(q(control),q(y)),'flat MSE benefit bounds',mseImprovementBounds(a,f),'other null MSE benefit bounds',mseImprovementBounds(a,control),'corr conservative',corrwide,'maxphase stress',max(dist(jmin(a),v)for v in minLs))
# An admissible stress witness, NOT the actual calibration or a parameter fit. Showing one
# failure and the nominal pass distinguishes genuine ambiguity from a loose outer bound.
widened=[v+(eps if v>my else -eps) for v in y]
print('admissible range-widening stress, percent',extent(widened),'errors in pp for dynamic and fixed', [abs(extent(v)-extent(widened)) for v in V[1:3]])
assert all(abs(extent(v)-extent(widened))>6 for v in V[1:3])
