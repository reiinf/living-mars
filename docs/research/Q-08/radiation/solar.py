#!/usr/bin/env python3
"""Read the two calibrated modes of the same top photodiode. No ground or target files are opened."""
import argparse,csv,hashlib,io,json,math,xml.etree.ElementTree as ET
from pathlib import Path
from extract import old,HERE

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--cache',type=Path,required=True);ap.add_argument('--fetch',action='store_true');args=ap.parse_args();sources=json.loads((HERE/'sources.json').read_text());ls=json.loads((HERE/'seasons.json').read_text());out={}
 for src in sources:
  if src['product']!='CAL_RDS':continue
  sol=src['sol'];url=src['url'];data=old.get(args.cache,url,args.fetch);lab=old.get(args.cache,url[:-4]+'.xml',args.fetch);assert hashlib.sha256(data).hexdigest()==src['sha256'] and hashlib.sha256(lab).hexdigest()==src['labelSha256'];root=ET.fromstring(lab);units={f.findtext('{*}name'):f.findtext('{*}unit') for f in root.findall('.//{*}Field_Delimited')};assert units['RDS_TOP_7']==units['RDS_TOP_7_HG']=='watt/m2';lo,hi=ls[str(sol)];agg=[[0.,0.,0,0,0] for i in range(48)];alt=math.radians;minHG=1e9;maxHG=-1e9
  for row in csv.DictReader(io.StringIO(data.decode('ascii'))):
   if not old.good(row,'ROVER_STILL') or row.get('ROVER_HGA_STILL')=='0':continue
   t=old.moment(row,sol); _,tstr=row['LTST'].split(); h,m,s=map(float,tstr.split(':'));lt=h+m/60+s/3600; dec=math.asin(math.sin(alt(25.19))*math.sin(alt(lo+(hi-lo)*t/24)));elev=math.degrees(math.asin(math.sin(alt(18.4))*math.sin(dec)+math.cos(alt(18.4))*math.cos(dec)*math.cos(alt(15*(lt-12)))));x=old.v(row,'RDS_TOP_7');hg=old.v(row,'RDS_TOP_7_HG');b=agg[min(47,int(t*2))]
   if old.valid(x,-1,700):x=max(0,x);b[3]+=1
   elif elev < -6 and old.valid(hg,-1,700):x=hg;b[4]+=1;minHG=min(minHG,hg);maxHG=max(maxHG,hg)
   else:continue
   b[0]+=t;b[1]+=x;b[2]+=1
  out[str(sol)]={'pairs':[None if n<30 else [round(t/n,6),round(max(0.,x/n),8),n,nL,nH] for t,x,n,nL,nH in agg],'nightHGboundsRawWm2':[minHG,maxHG],'nightHGsamples':sum(i[4] for i in agg)}
 (HERE/'solar-night.json').write_text(json.dumps({'schema':1,'sols':out},separators=(',',':'))+'\n')
if __name__=='__main__':main()
