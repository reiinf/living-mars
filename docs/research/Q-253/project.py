#!/usr/bin/env python3
"""Thin additive Pages projection of verified Q246 archive; never modify a source tree."""
from pathlib import Path as P
import argparse,sys,shutil,re,json,importlib.util
H=P(__file__).resolve().parent
s=importlib.util.spec_from_file_location('q229',H.parent/'Q-229/archive.py');A=importlib.util.module_from_spec(s);s.loader.exec_module(A)
R=A.R;sha=A.sha;pack=A.pack;req=A.req;read=R.read
MOUNT='preview/lm09-test/'; ROOT_ASSETS='../../../../assets/'; CAP=20_000_000; FILE_CAP=2000
def one(t,a,b):
 req(t.count(a)==1,'Q253 patch anchor '+a[:90]);return t.replace(a,b)
def patch(stage,bundle):
 old='../../shared-assets/'+bundle+'/';count=0
 for p in [stage/'index.html',stage/'style.css',*(stage/'src').iterdir()]:
  if not p.is_file():continue
  t=p.read_text();n=t.count(old)
  if n:p.write_text(t.replace(old,ROOT_ASSETS));count+=n
 req(count==14,'unexpected asset URL count '+str(count))
 p=stage/'src/resource-cache.mjs';t=p.read_text()
 # The origin+prefix comes only from the actual pinned edition document,
 # not from a query parameter or message; strict mount and leaf grammar.
 t=one(t,"function pathAllowed(category,u){\n const m=/\\/shared-assets\\/[a-f0-9]{64}\\/([^?#]+)$/.exec(u.pathname);if(!m||u.origin!==location.origin||u.search||u.hash)return false;\n const p=m[1];", """function rootAssetPath(u){
 const edition=new URL(document.baseURI);
 if(edition.origin!==location.origin||!/\\/preview\\/lm09-test\\/releases\\/[a-f0-9]{64}\\/(?:index\\.html)?$/.test(edition.pathname))return null;
 const root=new URL('../../../../assets/',edition);
 if(u.origin!==root.origin||u.search||u.hash||!u.pathname.startsWith(root.pathname))return null;
 const p=u.pathname.slice(root.pathname.length);
 return /^[A-Za-z0-9_./-]+$/.test(p)&&p.split('/').every(x=>x&&!x.startsWith('.'))?p:null;
}
function pathAllowed(category,u){
 const p=rootAssetPath(u);if(p===null)return false;""")
 t=one(t,"async function pinnedAsset(url){const a=await assetCatalog(),m=/\\/shared-assets\\/([a-f0-9]{64})\\/([^?#]+)$/.exec(new URL(url).pathname);if(!m||m[1]!==a.bundle||!Object.hasOwn(a.files,m[2]))throw Error('Asset absent from pinned catalog');catalogChecks++;return a.files[m[2]];}","async function pinnedAsset(url){const a=await assetCatalog(),p=rootAssetPath(new URL(url));if(p===null||!Object.hasOwn(a.files,p))throw Error('Asset absent from pinned catalog');catalogChecks++;return a.files[p];}")
 p.write_text(t)
 return count
def thin_validate(site,canonical,source):
 """Independent root/pins/manifest/row comparison; no symlinks or fake routing."""
 old,ds,_=R.validate_store(canonical);new=R.pointer(site/MOUNT);asset=R.inv(site/'assets');want={'active.json','index.html','switcher.mjs','policy.json'}
 req(len(old['retained'])==len(new['retained']),'retained count');ed=[]
 for oldid,i,d0 in zip(old['retained'],new['retained'],ds):
  d=R.read_edition(site/MOUNT,i);req(d['sourceCommit']==d0['sourceCommit']==source,'source commit lease')
  req(d['sharedAssets']==d0['sharedAssets'] and d['sharedAssets']['files']==asset,'root asset immutable lease')
  req(d['sharedChunks']==d0['sharedChunks'] and d['manifestSha256']==d0['manifestSha256'] and d['identity']==d0['identity'] and d['coverage']==d0['coverage'],'unchanged precomputed data')
  req(d['thinProjection']=={'schema':'living-mars-thin-root-assets-v1','canonicalEdition':oldid,'rootBundle':d0['sharedAssets']['bundle'],'rootRelative':ROOT_ASSETS},'projection binding')
  req(d['researchSourceSha256']['Q-253/project.py']==sha(P(__file__).read_bytes()),'projection source pin')
  base='releases/'+i+'/';want.add(base+'release.json')
  changed=[]
  for r,v in d['files'].items():
   R.leaf(site/MOUNT/(base+r),v);want.add(base+r)
   req(r in d0['files'],'no added shell leaf')
   if d0['files'][r]!=v:
    req(r.endswith(('.mjs','.js','.css','.html')),'data file changed');changed.append(r)
  req(set(d['files'])==set(d0['files']),'shell leaf count parity')
  for v in d['sharedChunks'].values():
   r='shared-chunks/'+v['sha256']+'.json.gz';R.leaf(site/MOUNT/r,v);want.add(r)
  rows=R.rows_of(site/MOUNT,i);req(rows==R.rows_of(canonical,oldid),'exact frames rollups archive')
  ed.append({'canonicalEdition':oldid,'edition':i,'changedFiles':sorted(changed),'rowCounts':[len(x) for x in rows],'rowsSha256':sha(pack([[k,rows[0][k],rows[2][k]] for k in sorted(rows[0])])),'manifest':d['manifestSha256'],'source':d['sourceCommit']})
 inv=R.inv(site/MOUNT);req(set(inv)==want,'thin inventory, no pooled map copies');n=sum(v['bytes'] for v in inv.values());req(n<=CAP and len(inv)<=FILE_CAP,'thin budget')
 for name in ('index.html','switcher.mjs','policy.json'):req((site/MOUNT/name).read_bytes()==(canonical/name).read_bytes(),'unchanged switcher')
 return {'files':len(inv),'bytes':n,'editions':ed,'inventorySha256':sha(pack(inv)),'assetFiles':len(asset),'assetBytes':sum(v['bytes'] for v in asset.values()),'assetBundle':sha(pack(asset))}
def project(recovered,base,out,source):
 """Recovered canonical Q241 tree supplies exact Q246 data, existing root is separate.
 Only mount is additive: never overwrite existing leaves (including Q21)."""
 req(not out.exists() and not (base/MOUNT).exists(),'fresh additive mount only');old,ds,_=R.validate_store(recovered/A.V);baseinv=A.inventory(base)
 req(all(d['sourceCommit']==source for d in ds),'source lease required')
 asset=R.inv(base/'assets')
 for d in ds: req(d['sharedAssets']['files']==asset and sha(pack(asset))==d['sharedAssets']['bundle'],'root maps differ; use full immutable asset bundle or cancel')
 req(not any(n.startswith(MOUNT) for n in baseinv),'mount collision')
 shutil.copytree(base,out);dest=out/MOUNT;dest.mkdir(parents=True)
 store=recovered/A.V
 for n in ('index.html','switcher.mjs','policy.json'):shutil.copyfile(store/n,dest/n)
 shutil.copytree(store/'shared-chunks',dest/'shared-chunks')
 ids={}
 for oldid,d0 in zip(old['retained'],ds):
  t=dest/'releases'/oldid;shutil.copytree(store/'releases'/oldid,t);(t/'release.json').unlink();patch(t,d0['sharedAssets']['bundle'])
  d=dict(d0);d['researchSourceSha256']=dict(d0['researchSourceSha256']);d['researchSourceSha256']['Q-253/project.py']=sha(P(__file__).read_bytes());d['thinProjection']={'schema':'living-mars-thin-root-assets-v1','canonicalEdition':oldid,'rootBundle':d0['sharedAssets']['bundle'],'rootRelative':ROOT_ASSETS};d['files']=R.inv(t);b=pack(d);i=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(i));ids[oldid]=i
 nn=[ids[i] for i in old['retained']];(dest/'active.json').write_bytes(pack({'schema':old['schema'],'active':nn[0],'previous':nn[1] if len(nn)>1 else None,'retained':nn}))
 proof=thin_validate(out,store,source);outinv=A.inventory(out);req({n:v for n,v in outinv.items() if not n.startswith(MOUNT)}==baseinv,'existing route parity')
 proof.update({'baseFiles':len(baseinv),'baseBytes':sum(v['bytes'] for v in baseinv.values()),'baseSha256':sha(pack(baseinv)),'siteBytes':sum(v['bytes'] for v in outinv.values()),'siteFiles':len(outinv),'sourceCommit':source,'siteSha256':sha(pack(outinv)),'mount':MOUNT,'canonicalPreviewBytes':sum(v['bytes'] for v in R.inv(store).values()),'ids':ids})
 return proof
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('recovered','base','out'):p.add_argument(n,type=P)
 p.add_argument('--head',required=True);a=p.parse_args();print(json.dumps(project(a.recovered,a.base,a.out,a.head),indent=2))
