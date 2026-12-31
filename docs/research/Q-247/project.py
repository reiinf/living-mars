#!/usr/bin/env python3
"""Read-only public route audit and explicitly incompatible optional Pages projection."""
import argparse,collections,html,importlib.util,json,os,posixpath,re,shutil,subprocess,tempfile,zipfile
from pathlib import Path as P
from html.parser import HTMLParser
from urllib.parse import urlsplit,unquote,quote
H=P(__file__).resolve().parent
s=importlib.util.spec_from_file_location('q229archive',H.parent/'Q-229/archive.py');A=importlib.util.module_from_spec(s);s.loader.exec_module(A)
REQ=A.req;REPO='reiinf/living-mars';PREFIX='https://reiinf.github.io/living-mars/'
RESEARCH='docs/research/';ARCHIVE='research-archive/'
APP_ROOTS={'Q-64','Q-142','Q-148','Q-184','Q-196','Q-197','Q-205'}
MAP_DIRS={'map','maps','assets','data','terrain','tiles','dem','mola','topography','grid','geography'}
MAP_NAME=re.compile(r'(?:mola|dem|grs|terrain|topogr|hypsometr|map|tile|atlas|crater|basin|watershed|elev|height|slope|geom|latlon|geograph|mesh|grid)',re.I)
PATH_LITERAL=re.compile(r"""(?:"|')((?:\.{0,2}/)?[A-Za-z0-9_./-]+\.(?:[A-Za-z0-9]{1,6})(?:\?[A-Za-z0-9_=&.-]+)?)(?:"|')""")
MD_LINK=re.compile(r"""\]\(\s*(?:<([^>]+)>|([^\s)]+))""")
MD_REF=re.compile(r"""^\s*\[[^]]+\]:\s*(?:<([^>]+)>|([^\s]+))""",re.M)
PAGES_LINK=re.compile(r"https?://reiinf\.github\.io/living-mars/[^\s'\")<>\]]+")
REPO_LINK=re.compile(r"https?://(?:github\.com/reiinf/living-mars|raw\.githubusercontent\.com/reiinf/living-mars)/[^\s'\")<>\]]+")
NPZ_TOKEN=re.compile(r"(?<![A-Za-z0-9_])([A-Za-z0-9_./*?{}\-]+\.npz)(?![A-Za-z0-9_])",re.I)
class HTMLRefs(HTMLParser):
 def __init__(self):super().__init__(convert_charrefs=True);self.refs=[];self.inline=[];self.in_code=0
 def handle_starttag(self,tag,attrs):
  if tag in ('script','style'):self.in_code+=1
  for k,v in attrs:
   if v and k in ('href','src','poster','action','data-src','data-href'):self.refs.append(v)
   if v and k=='srcset':self.refs.extend(x.strip().split()[0] for x in v.split(',') if x.strip())
 def handle_endtag(self,tag):
  if tag in ('script','style'):self.in_code=max(0,self.in_code-1)
 def handle_data(self,d):
  if self.in_code:self.inline.append(d)
def section(path):
 xs=path.split('/');return xs[2] if path.startswith(RESEARCH) and len(xs)>2 else ''
def norm(source,ref,existing):
 ref=html.unescape(ref).strip()
 if not ref or ref.startswith(('#','data:','mailto:','javascript:','blob:','tel:')):return None,'ignore'
 try:u=urlsplit(ref)
 except ValueError:return None,'ignore'
 if u.scheme or u.netloc:
  if u.hostname=='reiinf.github.io' and u.path.startswith('/living-mars/'):n=u.path[len('/living-mars/'):]
  elif 'github.com/reiinf/living-mars/' in ref or 'raw.githubusercontent.com/reiinf/living-mars/' in ref:return None,'repo'
  else:return None,'external'
 elif u.path.startswith('/living-mars/'):n=u.path[len('/living-mars/'):]
 elif u.path.startswith('/'):return None,'outside-project'
 else:n=posixpath.join(posixpath.dirname(source),unquote(u.path))
 n=posixpath.normpath(n)
 if n=='.':n='index.html'
 if n.startswith('../') or n.startswith('/'):return None,'outside-project'
 if n in existing:return n,'file'
 ix=n.rstrip('/')+'/index.html'
 if ix in existing:return ix,'file'
 if any(k.startswith(n.rstrip('/')+'/') for k in existing):return n,'directory'
 return n,'missing'
def literal_refs(n,t):
 out=[]
 if n.endswith('.html'):
  h=HTMLRefs();h.feed(t);out+=h.refs;t='\n'.join(h.inline)
 out+=PATH_LITERAL.findall(t)
 out+=re.findall(r'''url\(\s*['"]?([^\s)'"<>]+)['"]?\s*\)''',t)
 out+=re.findall(r'''@import\s+['"]([^'"]+)['"]''',t)
 return out
def markdown_refs(t):
 return [a or b for a,b in MD_LINK.findall(t)+MD_REF.findall(t)]+PAGES_LINK.findall(t)+REPO_LINK.findall(t)
def git_leaves(root,head):
 z=subprocess.check_output(['git','-C',str(root),'ls-tree','-r','-z',head]);out={}
 for entry in z.split(b'\0'):
  if not entry:continue
  meta,n=entry.decode().split('\t');mode,kind,h=meta.split(' ')
  if n.split('/')[0] in A.ROOTS and not n.startswith(A.Q):REQ(kind=='blob' and mode in ('100644','100755'),'Git source mode');out[n]=h
 return out
def source_map(root,head,base):
 inv=A.inventory(base);g=git_leaves(root,head);REQ(set(inv)==set(g),'complete Git public root')
 for n,h in g.items():
  b=(base/n).read_bytes();import hashlib;REQ(hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==h,'Git blob '+n)
 return inv,g
def protected_map(n):
 return bool(set(n.split('/')[2:-1])&MAP_DIRS or MAP_NAME.search(P(n).name))
def npz_geometry(p):
 # Inspect ZIP member names only; never load numerical arrays or compute physics.
 try:
  with zipfile.ZipFile(p) as z:keys={P(v).stem.lower() for v in z.namelist() if v.endswith('.npy')}
 except (OSError,ValueError,zipfile.BadZipFile):return 'unreadable-keep'
 if any(re.search(r'(^|_)(?:lat|lon|latitude|longitude|xyz|centroids?|vertices)($|_)',k) for k in keys):return 'coordinate-keys'
 if any(re.search(r'(?:mola|dem|topograph|elevat|terrain|hypsometr|geopotential|heightfield|height_grid)',k) for k in keys):return 'terrain-keys'
 if 'z' in keys and any(k in keys for k in ('area','a','dx','dy','mask','valid')):return 'grid-keys'
 return None

def scan(site):
 inv=A.inventory(site);existing=set(inv);htmlfiles=sorted(n for n in existing if n.endswith('.html'))
 dirs={section(n) for n in htmlfiles if n.startswith(RESEARCH)}|APP_ROOTS
 appfiles={n for n in existing if section(n) in dirs or n.startswith(A.V)}
 direct=set();named=set();script_named=set();browser_edges=set();md_edges=set();missing=set();repo_links=set();outside=set();external=set();wildcard_refs=set()
 bysection=collections.defaultdict(list)
 for n in existing:
  if n.endswith('.npz'):bysection[section(n)].append(n)
 def add(src,ref,edges,explicit=False):
  tgt,kind=norm(src,ref,existing)
  if kind=='file':
   edges.add((src,tgt));direct.add(tgt) if explicit else None
  elif kind=='missing':missing.add((src,tgt))
  elif kind=='repo':repo_links.add((src,ref))
  elif kind=='outside-project':outside.add((src,ref))
  elif kind=='external':external.add((src,ref))
 def named_npz(src,t,results):
  import fnmatch
  for ref in NPZ_TOKEN.findall(t):
   if ref.startswith('/tmp/') or ref.startswith('/workspace/'):continue
   tgt,_=norm(src,ref,existing)
   if tgt in existing:results.add(tgt)
   candidates=bysection.get(section(src),[])
   pattern=posixpath.basename(ref)
   if any(x in pattern for x in '*?{'):wildcard_refs.add((src,ref));results.update(p for p in candidates if fnmatch.fnmatch(posixpath.basename(p),pattern.replace('{','*').replace('}','*')))
   else:results.update(p for p in candidates if posixpath.basename(p)==pattern)
 # Discover actual code/HTML reference graph from all entrypoints and transitive local modules.
 todo=list(htmlfiles);seen=set()
 while todo:
  n=todo.pop()
  if n in seen:continue
  seen.add(n)
  if not n.endswith(('.html','.js','.mjs','.css')):continue
  t=(site/n).read_text(errors='replace')
  for ref in literal_refs(n,t):
   tgt,kind=norm(n,ref,existing)
   add(n,ref,browser_edges,explicit=n.endswith('.html'))
   if kind=='file' and tgt.endswith(('.html','.js','.mjs','.css')) and tgt not in seen:todo.append(tgt)
 # Whole research app directories and entire Q196 fixture archive deliberately retained to cover dynamic fetch/worker and JSON descriptors.
 for n in sorted(appfiles):
  if n.endswith(('.js','.mjs','.css','.html')):
   t=(site/n).read_text(errors='replace')
   for ref in literal_refs(n,t):add(n,ref,browser_edges)
  elif n.endswith('manifest.json'):
   try:
    def strings(x):
     if isinstance(x,str):
      if re.search(r'\.(?:json|gz|bin|webp|jpg|png)$',x):yield x
     elif isinstance(x,list):
      for v in x:yield from strings(v)
     elif isinstance(x,dict):
      for v in x.values():yield from strings(v)
    for ref in strings(json.loads((site/n).read_text())):add(n,ref,browser_edges)
   except (ValueError,UnicodeError):pass
 # All explicit Markdown local links, and conservative named/wildcard NPZ references.
 for n in sorted(existing):
  if n.endswith('.md'):
   t=(site/n).read_text(errors='replace')
   for ref in markdown_refs(t):add(n,ref,md_edges,True)
   named_npz(n,t,named)
  if n.startswith(RESEARCH) and n.endswith(('.py','.js','.mjs','.cjs','.sh')):
   named_npz(n,(site/n).read_text(errors='replace'),script_named)
 # Candidate limited to opaque research NPZ outside every browser app/actual map or data directory, all named and explicit references preserved.
 npz={n for n in existing if n.startswith(RESEARCH) and n.endswith('.npz')}
 maps={n for n in npz if protected_map(n)};browser_targets={v for _,v in browser_edges}
 hard=appfiles|direct|browser_targets|maps|named
 omitted=npz-hard
 conservative=omitted-script_named
 geometry={n:k for n in npz if (k:=npz_geometry(site/n)) is not None};map_conservative=conservative-set(geometry)
 def summary(ss):return {'files':len(ss),'bytes':sum(inv[n]['bytes'] for n in ss)}
 # Every original HTTP path must remain exact for strict mode. Even unlinked public bytes are reachable.
 groups={'all':summary(existing),'docs':summary({n for n in existing if n.startswith('docs/')}),'npz':summary(npz),'browserDirectories':summary(appfiles),'mapsOrDataProtectedNPZ':summary(maps),'explicitLinkedNPZ':summary(npz&direct),'namedOrWildcardMarkdownNPZ':summary(npz&named),'namedScriptNPZ':summary(npz&script_named),'candidateOmitted':summary(omitted),'conservativeOmitted':summary(conservative),'geometryHeaderProtectedNPZ':summary(set(geometry)),'mapConservativeOmitted':summary(map_conservative)}
 # Detect exact duplicate byte groups; different HTTP paths still have an independent public contract.
 d=collections.defaultdict(list)
 for n,v in inv.items():d[(v['sha256'],v['bytes'])].append(n)
 duplicates=[(k,v) for k,v in d.items() if len(v)>1]
 proof={'htmlEntrypoints':htmlfiles,'researchAppDirectories':sorted(dirs),'reachableCodeFiles':len(seen),'browserEdges':sorted(browser_edges),'markdownEdges':sorted(md_edges),'repoLinks':len(repo_links),'externalLinks':len(external),'knownMissingOrUnresolved':sorted(missing),'outsideProject':sorted(outside),'wildcardRefs':sorted(wildcard_refs),'groups':groups,'duplicateContentGroups':len(duplicates),'duplicateBytesHypothetical':sum(k[1]*(len(v)-1) for k,v in duplicates),'explicitLinkedOmitted':sorted(omitted&direct),'browserReferencedOmitted':sorted(omitted&browser_targets),'namedMarkdownOmitted':sorted(omitted&named),'mapDataOmitted':sorted(omitted&maps),'scriptReferencedOmitted':sorted(omitted&script_named),'omitted':sorted(omitted),'conservativeOmitted':sorted(conservative),'geometryHeaderProtected':geometry,'mapConservativeOmitted':sorted(map_conservative)}
 return inv,proof
def archive_index(entries,head):
 # No redirect/stub at old data URLs: those would return wrong bytes/MIME/HTTP status.
 links=[]
 for n,v in sorted(entries.items()):
  raw='https://raw.githubusercontent.com/'+REPO+'/'+head+'/'+quote(n,safe='/')
  blob='https://github.com/'+REPO+'/blob/'+head+'/'+quote(n,safe='/')
  links.append({'path':n,'oldUrl':PREFIX+quote(n,safe='/'),'sourceUrl':blob,'downloadUrl':raw,**v})
 j=A.pack({'schema':'living-mars-optional-research-catalog-v1','sourceCommit':head,'warning':'EXPERIMENT: old direct Pages file URLs would be removed; this is not a transparent redirect or approved publication.','entries':links})
 page='''<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Архив исследований (опыт)</title><style>body{font:16px system-ui;max-width:70rem;margin:2rem auto;padding:0 1rem;color:#ddd;background:#15191e}a{color:#8fd4ff}li{margin:.5rem 0;overflow-wrap:anywhere}input{width:min(28rem,90%)}</style><h1>Архив исследований: опыт</h1><p>Этот вариант не развёрнут. Старые прямые URL отсутствующих файлов не сохраняются. Здесь ссылки на точные Git-версии; сайт и исходный Git-архив не изменены.</p><label>Найти файл: <input id="query" type="search"></label><p id="count"></p><ul id="items"></ul><script type="module">const d=await(await fetch('./index.json')).json(),q=document.getElementById('query'),root=document.getElementById('items');function render(){const a=d.entries.filter(x=>x.path.toLowerCase().includes(q.value.toLowerCase()));document.getElementById('count').textContent=a.length+' файлов';root.replaceChildren(...a.slice(0,200).map(x=>{const li=document.createElement('li'),l=document.createElement('a');l.href=x.downloadUrl;l.textContent=x.path;li.append(l,' · '+x.bytes+' B');return li}))}q.oninput=render;render();</script></html>'''.encode()
 return {'index.json':j,'index.html':page},links
def make(site,out,root,head,mode='strict',ack=False):
 REQ(not out.exists() and out.resolve()!=root and root not in out.resolve().parents,'fresh external output')
 inv,proof=scan(site);g=git_leaves(root,head)
 if mode=='strict':removed=set()
 elif mode in ('candidate','conservative','map-conservative'):
  REQ(ack,'old raw route change requires explicit research acknowledgement');removed=set(proof[{'candidate':'omitted','conservative':'conservativeOmitted','map-conservative':'mapConservativeOmitted'}[mode]])
 else:raise ValueError(mode)
 entries={}
 for n in sorted(removed):
  b=(site/n).read_bytes();import hashlib;REQ(n in g and hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==g[n],'omitted source bytes must be real pinned Git blob')
  entries[n]={**inv[n],'gitBlob':g[n]}
 with tempfile.TemporaryDirectory(dir=out.parent,prefix='.q247-projection-') as td:
  s=P(td)/'site';s.mkdir()
  for n in sorted(set(inv)-removed):p=s/n;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(site/n,p)
  generated={}
  if removed:
   REQ(not any(n.startswith(ARCHIVE) for n in inv),'archive route collision')
   (s/ARCHIVE).mkdir();files,links=archive_index(entries,head)
   for n,b in files.items():(s/ARCHIVE/n).write_bytes(b);generated[ARCHIVE+n]={'bytes':len(b),'sha256':A.sha(b)}
   if mode=='map-conservative':
    REQ('404.html' not in inv,'never replace an existing 404')
    b=(H/'migration-404.html').read_bytes();(s/'404.html').write_bytes(b);generated['404.html']={'bytes':len(b),'sha256':A.sha(b)}
  actual=A.inventory(s);expected={n:v for n,v in inv.items() if n not in removed};REQ(actual=={**expected,**generated},'projection byte inventory')
  if mode=='strict':REQ(actual==inv,'strict cannot change any old route')
  os.rename(s,out)
 proof['projection']={'mode':mode,'strictRoutePreserving':not removed,'sourceCommit':head,'fullBytes':sum(v['bytes'] for v in inv.values()),'projectedBytes':sum(v['bytes'] for v in actual.values()),'fullFiles':len(inv),'projectedFiles':len(actual),'removedRoutes':len(removed),'removedBytes':sum(inv[n]['bytes'] for n in removed),'generated':generated,'sourceInventorySha256':A.sha(A.pack(inv)),'projectedInventorySha256':A.sha(A.pack(actual)),'removedInventory':entries}
 return proof
def recover(projected,out,root,head,full_inv):
 REQ(not out.exists(),'fresh recovery');pin=git_leaves(root,head)
 with tempfile.TemporaryDirectory(dir=out.parent,prefix='.q247-recover-') as td:
  s=P(td)/'site';s.mkdir();got=A.inventory(projected)
  for n,v in full_inv.items():
   p=s/n;p.parent.mkdir(parents=True,exist_ok=True)
   if n in got:
    REQ(got[n]==v,'kept file drift');shutil.copyfile(projected/n,p)
   else:
    REQ(n in pin,'non-Git payload missing');b=subprocess.check_output(['git','-C',str(root),'cat-file','blob',pin[n]]);REQ(len(b)==v['bytes'] and A.sha(b)==v['sha256'],'exact archived source leaf');p.write_bytes(b)
  REQ(A.inventory(s)==full_inv,'full exact recovery');os.rename(s,out)
 return {'files':len(full_inv),'bytes':sum(v['bytes'] for v in full_inv.values()),'sha256':A.sha(A.pack(full_inv)),'restoredGitLeaves':len(set(full_inv)-set(got))}
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('site','out','root'):p.add_argument(n,type=P)
 p.add_argument('--head',required=True);p.add_argument('--mode',choices=['strict','candidate','conservative','map-conservative'],default='strict');p.add_argument('--ack-route-change',action='store_true');p.add_argument('--proof',type=P,required=True);x=p.parse_args()
 proof=make(x.site,x.out,x.root,x.head,x.mode,x.ack_route_change);x.proof.write_bytes(A.pack(proof));print(json.dumps(proof['projection']|{'removedInventory':len(proof['projection']['removedInventory'])}))
