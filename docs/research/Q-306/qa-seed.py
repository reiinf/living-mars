import sys,hashlib,io,zipfile,json,pathlib,math,stat
b=pathlib.Path(sys.argv[1]).read_bytes();sha=lambda x:hashlib.sha256(x).hexdigest();assert len(b)==441748 and sha(b)=='a8f1ba17dec0bdf1f6e672484e23fbfb1b8681ed0bf25a4c67edd092f928989e'
z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
q=json.loads(z.read('proof.json'));m=json.loads(z.read('index.json'));assert sha(z.read('proof.json'))=='4821c6f6a7297edd7846dc9b762565cab46d64a2536b10d488e66c548a556e9f';assert sha(z.read('index.json'))==q['manifestSha256']=='5c2ffb2356a7668b6f5c8a918ff845cdbce7eb4c5a8b85882930977ad4691299'
assert q['mode']=='cold-full-daily' and q['parent'] is None and q['lastCompletedDay']==m['lastCompletedDay']==224 and len(q['history'])==225
assert len(z.namelist())==227 and len(set(z.namelist()))==227 and set(z.namelist())=={'proof.json','index.json',*[r['href']for r in q['history']]}
for x in z.infolist():assert not x.is_dir() and not x.flag_bits&1 and x.compress_type in (0,8) and not stat.S_ISLNK(x.external_attr>>16) and 0<x.file_size<=2*1024*1024
root=pathlib.Path('.');world=(root/'data/world.json').read_bytes();clock=(root/'data/observation-clock.json').read_bytes();assert sha(world)==m['worldSha256'] and sha(clock)==m['clockSha256'];assert all(sha((root/p).read_bytes())==h for p,h in m['engineFiles'])
engine=sha(json.dumps(m['engineFiles'],separators=(',',':')).encode());assert engine==m['engineSha256'];assert q['generatedUtc']==m['generatedUtc']
key=json.dumps(json.loads(world),separators=(',',':'),ensure_ascii=False);gas0=None;water0=None;last=None;worstWater=worstGas=worstP=0.;n=total=0
for i,r in enumerate(q['history']):
 assert r['day']==i and r['href']==f"shards/{i}-{r['sha256']}.json" and 0<r['bytes']<=65536
 c=z.read(r['href']);assert len(c)==r['bytes'] and sha(c)==r['sha256'];total+=len(c);x=json.loads(c);assert x['schema']=='living-mars-checkpoint-v1' and x['day']==i and x['worldKey']==key and x['frame']['day']==i
 f=x['frame'];g=f['gasState'];gas={k:math.fsum(g[j][k]for j in ('air','deep','bound','escaped'))for k in g['air']};water=[math.fsum(site['column'][k] for k in ('ice','liquid','vapor'))for site in f['sites']]
 if i==0:gas0=gas;water0=water
 worstGas=max(worstGas,max(abs(gas[k]-gas0[k])for k in gas));worstWater=max(worstWater,max(abs(a-b)for a,b in zip(water,water0)));worstP=max(worstP,abs(math.fsum(g['air'].values())-f['pressure']))
 assert all(math.isfinite(v) and v>=0 for group in g.values() for v in group.values());assert all(site['column'][k]>=0 for site in f['sites'] for k in ('ice','liquid','vapor'));assert all(0<=note['day']<=i for note in x['notes']);assert last is None or f['gasState']['bound']['o2']>=last;last=f['gasState']['bound']['o2'];n+=1
assert all(q['history'][r['day']]==r for r in m['shards']);assert [r['day'] for r in m['shards']]==[0,128,224]
fidx=json.loads((root/'docs/research/Q-285/fixture/index.json').read_bytes());exact=[]
for r in fidx['shards']:
 p=root/'docs/research/Q-285/fixture'/r['href'];assert z.read(r['href'])==p.read_bytes();exact.append(r['day'])
assert worstGas<1e-10 and worstWater<1e-10 and worstP<1e-10
print(json.dumps({'status':'PASS','actualArtifactBytes':len(b),'actualArtifactSHA':sha(b),'rawHistoryBytes':total,'files':len(z.namelist()),'dailyPaths':n,'oldPublicFixtureDaysExact':exact,'worstGasStock':worstGas,'worstWaterStockKgM2':worstWater,'worstPressureEq':worstP,'engineSHA':engine,'tip':m['lastCompletedDay']},indent=2))
