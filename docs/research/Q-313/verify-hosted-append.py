"""Read-only independent byte comparison of the two actual Q294 hosted artifacts.
Use authenticated downloads; no mutation or re-running of Actions."""
import argparse,hashlib,io,json,math,stat,zipfile
from pathlib import Path
sha=lambda b:hashlib.sha256(b).hexdigest()
BASE='35583333c247d31c7b0909171360e4e0fe91cc23'
SEED={'run':53249785781,'artifact':18445349155,'bytes':441748,'zip':'a8f1ba17dec0bdf1f6e672484e23fbfb1b8681ed0bf25a4c67edd092f928989e','proof':'4821c6f6a7297edd7846dc9b762565cab46d64a2536b10d488e66c548a556e9f','manifest':'5c2ffb2356a7668b6f5c8a918ff845cdbce7eb4c5a8b85882930977ad4691299','head':'8b6a07f249d9851f483d4f73280f05ef9b27db86','tip':224}
APPEND={'run':53253565718,'artifact':18447857213,'bytes':443932,'zip':'d16a89b67330763bd974c9aae4e19926e36afb9d6ff34f4662c85ce8747b7814','proof':'08074f7540d77987817a461b64eadaf2801aba5a1bfecc4f7d08be73288820a9','manifest':'137ce9d9cd1fa833e770a5ae46d2227f5fca4018a0bc5701744d5a23c6bcbcf6','head':'42e278e0a2e215330c186be1631a703aa435c30b','tip':225}
def inspect(path,pin):
 b=Path(path).read_bytes();assert len(b)==pin['bytes'] and sha(b)==pin['zip'];z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
 raw=z.read('proof.json');idx=z.read('index.json');assert sha(raw)==pin['proof'] and sha(idx)==pin['manifest'];p=json.loads(raw);m=json.loads(idx)
 assert p['runId']==pin['run'] and p['lastCompletedDay']==m['lastCompletedDay']==pin['tip'] and p['headSha']==pin['head'] and p['baseSha']==BASE and p['manifestSha256']==pin['manifest'] and p['branch']=='mars-shadow/q294-jan02' and p['workflowId']==477445647 and p['runAttempt']==1 and p['event']=='push' and p['compatEpoch']==1
 names=z.namelist();assert len(names)==len(set(names))==pin['tip']+3 and set(names)=={'proof.json','index.json',*[r['href'] for r in p['history']]}
 for x in z.infolist():assert not x.is_dir() and not x.flag_bits&1 and x.compress_type in (0,8) and not stat.S_ISLNK(x.external_attr>>16) and 0<x.file_size<=2*1024*1024
 rows=[];assert len(p['history'])==pin['tip']+1
 for i,r in enumerate(p['history']):
  assert r['day']==i and r['href']==f"shards/{i}-{r['sha256']}.json";d=z.read(r['href']);assert len(d)==r['bytes'] and sha(d)==r['sha256'] and 0<len(d)<=65536
  c=json.loads(d);assert c['day']==c['frame']['day']==i;rows.append(d)
 assert all(p['history'][r['day']]==r for r in m['shards']);return p,m,rows,len(idx)
def main(a,b):
 p,m,old,ni=inspect(a,SEED);q,n,new,nj=inspect(b,APPEND)
 assert q['mode']=='warm-suffix-daily' and p['mode']=='cold-full-daily' and p['parent'] is None
 assert q['parent']=={'runId':SEED['run'],'artifactId':SEED['artifact'],'artifactDigest':'sha256:'+SEED['zip'],'manifestSha256':SEED['manifest'],'day':SEED['tip']}
 assert q['history'][:-1]==p['history'] and new[:-1]==old and len(new)==len(old)+1
 assert [s['day']for s in m['shards']]==[0,128,224] and [s['day']for s in n['shards']]==[0,128,225]
 for k in ('worldSha256','clockSha256','engineSha256','engineFiles','mathSha256','producerRuntime','coverageCapDay','strideDays'):assert m[k]==n[k]
 root=Path('.');assert sha((root/'data/world.json').read_bytes())==n['worldSha256'] and sha((root/'data/observation-clock.json').read_bytes())==n['clockSha256'];assert all(sha((root/f).read_bytes())==digest for f,digest in n['engineFiles'])
 def stocks(b):
  f=json.loads(b)['frame'];g=f['gasState'];return ({k:math.fsum(g[j][k]for j in ('air','deep','bound','escaped'))for k in g['air']},[math.fsum(site['column'][k] for k in ('ice','liquid','vapor'))for site in f['sites']],math.fsum(g['air'].values())-f['pressure'])
 g0,w0,_=stocks(new[0]);g,w,res=stocks(new[-1]);eg=max(abs(g[k]-g0[k])for k in g);ew=max(abs(a-b)for a,b in zip(w,w0));assert max(eg,ew,abs(res))<1e-10
 print(json.dumps({'status':'PASS','seed':SEED,'append':APPEND,'exactCommonDailyFiles':len(old),'newDailyFiles':len(new)-len(old),'previousRawHistoryBytes':sum(map(len,old)),'newRawHistoryBytes':sum(map(len,new)),'newDayBytes':len(new[-1]),'newDaySha256':sha(new[-1]),'oldManifestPlusHistory':ni+sum(map(len,old)),'newManifestPlusHistory':nj+sum(map(len,new)),'terminalStockErrors':{'gas':eg,'waterKgM2':ew,'pressure':abs(res)},'physicsIdentityPreserved':True,'scope':'actual authenticated hosted ZIP bytes, no external writes'},indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('seed');p.add_argument('append');args=p.parse_args();main(args.seed,args.append)
