"""Independent tiny test graph exercises actual Q310 verifier + Q319 retrieval/retention. No network."""
import gzip, json, os, sys, tempfile, urllib.error, importlib.util
from pathlib import Path
HERE=Path(__file__).resolve().parent
R=Path(os.environ.get('Q319_TEST_REPO',HERE.parents[2])).resolve()
sys.path.insert(0,str(R/'docs/research/Q-310'));import stage as st;from candidate import verify_release
spec=importlib.util.spec_from_file_location('retain',HERE/'retain-runtime.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
sha=m.sha;pack=lambda x:json.dumps(x,separators=(',',':')).encode();N=0
class Fake:
 def __init__(self,objects):self.objects=objects;self.calls=[]
 def get(self,k,cap,absent=False):
  self.calls.append(k)
  if k not in self.objects:
   if absent:return None
   raise OSError('missing')
  b=self.objects[k];assert len(b)<=cap;return b

def eq(a,b):
 global N;assert a==b,(a,b);N+=1

def fail(fn):
 global N
 try:fn()
 except (ValueError,OSError,AssertionError,KeyError,TypeError):N+=1
 else:raise AssertionError('unexpected acceptance')

def fixture(when,suffix,extra=None):
 identity='a'*64;source='b'*40;projected='c'*64;end=m.canonical_time(when)+86400000;coverage={'startUtcMs':0,'endUtcMs':end}
 rawboot=pack({'meta':{'identitySha256':identity,'sourceCommit':source,'generatedUtc':when,'coverage':coverage,'presentationProjection':{'projectedRowsSha256':projected},'sourceManifests':{}}});boot=gzip.compress(rawboot,mtime=0);group=gzip.compress(b'group'+suffix,mtime=0)
 obj=lambda kind,b,raw=None:{'file':kind+'-'+sha(b)+'.bin','sha256':sha(b),'bytes':len(b),**({'rawBytes':raw} if raw else {})}
 bp=obj('boot',boot,len(rawboot));gp=obj('group',group);q={'poolSchema':'living-mars-shared-pool-v1','identity':identity,'sourceCommit':source,'projectedRowsSha256':projected,'end':end,'boot':bp,'shards':[],'groups':[gp],'rows':1};qb=pack(q)
 files={'src/transport-pin.mjs':b'export const TRANSPORT=Object.freeze('+qb+b');\n','index.html':b'index'+suffix,'style.css':b'css'}
 if extra:files.update(extra)
 d={'schema':'living-mars-rollover-release-v1','workerProtocol':'living-mars-current-prime-v1','identity':identity,'generatedUtc':when,'coverage':coverage,'sourceCommit':source,'projectedRowsSha256':projected,'transportSha256':sha(qb),'files':[{'path':k,'bytes':len(b),'sha256':sha(b)} for k,b in files.items()]}
 db=pack(d);ep='ed-'+sha(db);p={'schema':'living-mars-active-release-v1','release':ep,'descriptorSha256':sha(db),'identity':identity,'generatedUtc':when,'end':end};pb=pack(p)
 return p,pb,{'active.json':pb,ep+'/release.json':db,**{ep+'/'+k:b for k,b in files.items()},'pool/'+bp['file']:boot,'pool/'+gp['file']:group}
old,ob,objects=fixture('2027-01-02T04:37:00.000Z',b'A');new,nb,objects2=fixture('2027-01-03T04:37:00.000Z',b'B')
with tempfile.TemporaryDirectory() as td:
 p=Path(td);a=p/'a';a.mkdir();fp=Fake(objects);eq(m.get_pointer(fp),ob);ptr,decoded,files,pool=m.materialize(fp,ob,a,st,verify_release,new);eq(decoded,old);eq(len(files),4);eq(len(pool),2);eq(set(fp.calls),set(objects));eq(verify_release(a,ptr,sha(ob))[0],old)
 eq(m.get_pointer(Fake({})),None);fail(lambda:m.materialize(Fake(objects),ob,p/'notcreated',st,verify_release,dict(new,identity='d'*64)));fail(lambda:m.materialize(Fake(objects),ob,p/'notcreated',st,verify_release,old))
 for i,k in enumerate([k for k in objects if k!='active.json']):
  bad=dict(objects);bad[k]=bad[k]+b'!';q=p/str(i);q.mkdir();fail(lambda:m.materialize(Fake(bad),ob,q,st,verify_release,new))
  missing=dict(objects);missing.pop(k);q=p/('missing'+str(i));q.mkdir();fail(lambda:m.materialize(Fake(missing),ob,q,st,verify_release,new))
 for i,k in enumerate(('../outside','src/../outside','src/nested/deep.js','/root.html','src/.hidden')):
  pp,bb,oo=fixture('2027-01-02T04:37:00.000Z',b'A',{k:b'bad'});q=p/('unsafe'+str(i));q.mkdir();fail(lambda:m.materialize(Fake(oo),bb,q,st,verify_release,new));eq((p/'outside').exists(),False)
 # Actual finalizer (minimal synthetic full sealed generation fixture)
 os.environ['Q318_SOURCE_COMMIT']='b'*40;st.HEAD='b'*40
 for mode in ('initial','retain','moved','corrupt'):
  w=p/mode;stage=w/'stage';gens=stage/'generations';gens.mkdir(parents=True);site=w/'site';site.mkdir();prefix=site/'docs/research/Q-295'
  for k,b in objects2.items():m.prop(prefix/k,b)
  m.prop(site/'legacy-index.html',b'legacy');m.prop(site/'index.html',b'new root');m.prop(site/'old-research.txt',b'proof stays');inv=st.files(site);pointer=st.seal(gens,site,inv,{})
  original=gens/pointer['generation']/'site';report={'status':'PASS-local-preview','head':st.HEAD,'candidate':st.metrics(inv),'candidatePointer':pointer,'receipt':{'active':new},'browser':{'status':'PASS'}};(stage/'stage-receipt.json').write_bytes(pack(report))
  class Moving(Fake):
   def get(self,k,cap,absent=False):
    if k=='active.json' and k in self.calls:return nb
    return super().get(k,cap,absent)
  if mode in ('moved','corrupt'):
   pp=Moving(objects) if mode=='moved' else Fake(dict(objects,**{old['release']+'/index.html':b'wrong'}));fail(lambda:m.finalize(R,w,pp));eq(st.files(original),inv);continue
  rr=m.finalize(R,w,Fake({} if mode=='initial' else objects));final=Path(rr['site']);eq(rr['prior'],None if mode=='initial' else old);eq(rr['priorPointerSHA'],'absent' if mode=='initial' else sha(ob));eq((final/'old-research.txt').read_bytes(),b'proof stays');eq((final/'legacy-index.html').read_bytes(),b'legacy');eq((final/'index.html').read_bytes(),b'new root');eq((final/'docs/research/Q-295/active.json').read_bytes(),nb);eq(st.files(original),inv)
  if mode=='retain':
   for k,b in objects.items():
    if k!='active.json':eq((final/'docs/research/Q-295'/k).read_bytes(),b)
print(json.dumps({'status':'PASS','checks':N,'scope':'synthetic, actual Q310 verifier and local stage; no Pages or real producer run'}))
