from pathlib import Path
import math,collections,statistics,hashlib,json
p=Path(__file__).parent
records={}
for line in (p/'vl_tbin.dat').read_text().splitlines():
 if not line.strip():continue
 a=line[:4].strip();y=int(line[4:6]);ls=float(line[6:14]);sol=int(line[14:19]);t=float(line[85:92]);flag=line[99:102].strip()
 if not flag and 100<t<350: records.setdefault((a,y,sol),[]).append((ls,t))
cells=collections.defaultdict(list)
for (a,y,s),r in records.items():
 # actual, non-interference bins only, at least 22/25 sampled
 if len(r)>=22: cells[(a,y,int(r[0][0]/10))].append(sum(t for _,t in r)/len(r))
data={"source":"https://atmos.nmsu.edu/PDS/data/vl_1001/data/vl_tbin.dat","sha256":hashlib.sha256((p/'vl_tbin.dat').read_bytes()).hexdigest(),"label":"https://atmos.nmsu.edu/PDS/data/vl_1001/data/vl_tbin.lbl","rule":"fixed fields; no NLI flags, 100<T<350; at least22 of25 time bins/day; 10-degree Ls bin median of mean daily T, count>=3; earliest qualifying bin approximates Ls/day","stations":{}}
for (a,y,b),r in cells.items():
 if len(r)>=3:data["stations"].setdefault(a+str(y),[]).append([b*10+5,len(r),round(statistics.median(r),4)])
for r in data["stations"].values():r.sort()
(p/'viking-temperature.json').write_text(json.dumps(data,indent=2)+'\n')
print({k:len(v) for k,v in data['stations'].items()})

