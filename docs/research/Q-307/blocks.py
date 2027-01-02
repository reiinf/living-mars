"""Read-only Q294 actual proof archive partition experiment. No external writes."""
import argparse,gzip,hashlib,io,json,struct,statistics,zipfile
from pathlib import Path
SHA=lambda b:hashlib.sha256(b).hexdigest()
MAGIC=b'LMRAW1\0'; LIMIT=64
def jd(o):return json.dumps(o,sort_keys=True,separators=(',',':')).encode()
def load(zpath):
 b=Path(zpath).read_bytes();assert SHA(b)=='a8f1ba17dec0bdf1f6e672484e23fbfb1b8681ed0bf25a4c67edd092f928989e';z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
 q=json.loads(z.read('proof.json'));m=json.loads(z.read('index.json'));assert SHA(z.read('proof.json'))=='4821c6f6a7297edd7846dc9b762565cab46d64a2536b10d488e66c548a556e9f';assert SHA(z.read('index.json'))==q['manifestSha256'];assert m['lastCompletedDay']==224 and len(q['history'])==225
 rows=[]
 for i,h in enumerate(q['history']):
  b=z.read(h['href']);assert h['day']==i and h['bytes']==len(b) and h['sha256']==SHA(b);rows.append(b)
 return q,m,rows
def pack(rows,first):
 raw=bytearray(MAGIC+struct.pack('>II',first,len(rows)))
 for i,b in enumerate(rows,first):
  assert 0<len(b)<=65536 and json.loads(b)['day']==i;raw+=struct.pack('>II',i,len(b))+bytes.fromhex(SHA(b))+b
 c=gzip.compress(bytes(raw),compresslevel=9,mtime=0)
 return {'first':first,'last':first+len(rows)-1,'entries':len(rows),'rawBytes':len(raw),'bytes':len(c),'sha256':SHA(c)},c
def unpack(meta,c,pins):
 assert len(c)==meta['bytes'] and SHA(c)==meta['sha256'];assert 0<meta['entries']<=LIMIT and meta['last']-meta['first']+1==meta['entries'];assert 0<meta['rawBytes']<=LIMIT*(65536+40)+len(MAGIC)+8
 with gzip.GzipFile(fileobj=io.BytesIO(c)) as f:raw=f.read(meta['rawBytes']+1);assert len(raw)==meta['rawBytes'] and f.read(1)==b''
 assert raw.startswith(MAGIC);pos=len(MAGIC);first,n=struct.unpack_from('>II',raw,pos);pos+=8;assert (first,n)==(meta['first'],meta['entries']);result=[]
 for i in range(first,first+n):
  d,k=struct.unpack_from('>II',raw,pos);pos+=8;h=raw[pos:pos+32].hex();pos+=32;assert d==i and 0<k<=65536;b=raw[pos:pos+k];pos+=k;assert len(b)==k and SHA(b)==h==pins[i]['sha256'] and k==pins[i]['bytes'] and json.loads(b)['day']==i;result.append(b)
 assert pos==len(raw);return result
def edition(rows,pins,identity):
 m={'schema':'living-mars-raw-block-research-v1','identity':identity,'tip':len(rows)-1,'groups':[]};pool={}
 for start in range(0,len(rows),LIMIT):
  d,c=pack(rows[start:start+LIMIT],start);assert d['sha256'] not in pool;m['groups'].append(d);pool[d['sha256']]=c
 return m,pool,SHA(jd(m))
def restore(m,pool,pins,expected,identity):
 assert SHA(jd(m))==expected and m['identity']==identity and m['schema']=='living-mars-raw-block-research-v1';r=[];assert 0<=m['tip']<len(pins)
 for i,d in enumerate(m['groups']):
  assert d['first']==len(r) and (d['entries']==LIMIT or i==len(m['groups'])-1);r+=unpack(d,pool[d['sha256']],pins)
 assert len(r)==m['tip']+1;return r
def main(path):
 q,m,rows=load(path);identity={k:m[k]for k in ('worldSha256','clockSha256','engineSha256','mathSha256','producerRuntime')};pins=q['history'];a,p1,h1=edition(rows[:209],pins,identity);b,p2,h2=edition(rows,pins,identity);assert restore(a,p1,pins,h1,identity)==rows[:209];assert restore(b,p2,pins,h2,identity)==rows
 overlap=set(p1)&set(p2);assert len(overlap)==3 and all(p1[k]==p2[k]for k in overlap)
 rejects=[]
 def reject(name,fn):
  try:fn()
  except (AssertionError,KeyError,ValueError,EOFError,struct.error,OSError):rejects.append(name);return
  raise AssertionError('accepted invalid '+name)
 d=b['groups'][-1];bad=dict(p2);c=p2[d['sha256']];bad[d['sha256']]=c[:-1]+bytes([c[-1]^1]);reject('changed block',lambda:restore(b,bad,pins,h2,identity));bad=dict(p2);del bad[d['sha256']];reject('missing block',lambda:restore(b,bad,pins,h2,identity))
 bad={**b,'groups':b['groups'][1:]};reject('missing prefix with repinned manifest',lambda:restore(bad,p2,pins,SHA(jd(bad)),identity));bad={**b,'groups':list(reversed(b['groups']))};reject('reordered blocks with repinned manifest',lambda:restore(bad,p2,pins,SHA(jd(bad)),identity));bad={**b,'tip':223};reject('wrong tip',lambda:restore(bad,p2,pins,h2,identity));bad={**b,'identity':{**identity,'mathSha256':'0'*64}};reject('wrong physical identity',lambda:restore(bad,p2,pins,SHA(jd(bad)),identity));reject('wrong trusted manifest hash',lambda:restore(b,p2,pins,'0'*64,identity));wrong=[dict(x)for x in pins];wrong[224]['sha256']='0'*64;reject('untrusted leaf pin',lambda:restore(b,p2,wrong,h2,identity))
 sizes=[len(x)for x in rows];late=sizes[-64:];forecasts=[{'days':n,'rawDailyMeanBytes':round(statistics.mean(sizes)*n),'rawLate64MeanBytes':round(statistics.mean(late)*n),'conditionalShadowRawPlus1KiBPerDayBytes':round((statistics.mean(late)+1024)*n),'blockGzipOneActual64DayTemplateBytes':round((b['groups'][2]['bytes']/64)*n)}for n in (1000,2000,10000,36526)]
 result={'scope':'actual seed rows0..224 with actual prefix0..208 subset, not second hosted run or new physical evolution','artifactSHA':'a8f1ba17dec0bdf1f6e672484e23fbfb1b8681ed0bf25a4c67edd092f928989e','sourceManifestSHA':q['manifestSha256'],'actualZipBytes':441748,'blocksOfDays':LIMIT,'actualRawLeavesBytes':sum(sizes),'minimumLeafBytes':min(sizes),'maximumLeafBytes':max(sizes),'recent64MeanLeafBytes':statistics.mean(late),'prefix':{'tip':a['tip'],'manifestSHA':h1,'manifestBytes':len(jd(a)),'groups':a['groups'],'compressedBytes':sum(map(len,p1.values()))},'extended':{'tip':b['tip'],'manifestSHA':h2,'manifestBytes':len(jd(b)),'groups':b['groups'],'compressedBytes':sum(map(len,p2.values()))},'exactRebuiltPaths':{'prefix':209,'extended':225},'unchangedGroups':len(overlap),'unchangedBytes':sum(len(p2[k])for k in overlap),'newTailCompressedBytes':sum(len(p2[k])for k in set(p2)-overlap),'onlyNewDailyRawBytes':sum(sizes[209:]),'rejects':rejects,'syntheticSizeEstimatesNotPhysicalPrediction':forecasts}
 print(json.dumps(result,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('seed_zip');main(p.parse_args().seed_zip)
