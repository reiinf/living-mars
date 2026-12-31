#!/usr/bin/env python3
"""Build a finite, pinned research-only demo. Root is read-only. No solver or duplicated maps."""
from pathlib import Path as P
import argparse,sys,importlib.util,shutil,re,json,datetime as dt
H=P(__file__).resolve().parent
sys.path.insert(0,str(H.parent/'Q-253'))
s=importlib.util.spec_from_file_location('q253_project',H.parent/'Q-253'/'project.py');T=importlib.util.module_from_spec(s);s.loader.exec_module(T)
A=T.A;R=T.R;req=A.req;sha=A.sha;pack=A.pack;read=R.read
HEAD='ce3e89b6283cf180a3acc46c8a0f5cb7e79e5af5';MOUNT='docs/research/Q-259/demo/';ROOT_ASSETS='../../../../../../assets/';CAP=5_000_000;FILE_CAP=250;LEAF_CAP=900_000
T.ROOT_ASSETS=ROOT_ASSETS
def one(t,a,b):req(t.count(a)==1,'Q259 patch anchor '+a[:90]);return t.replace(a,b)
DIRECT="""// Q259 finite snapshot: shared root map bytes must still match the old descriptor.
const DIRECT_CAPS=Object.freeze({'mars-viking.jpg':512*1024,'mola-height.bin':512*1024,'regional-atlas/manifest.json':64*1024,'ice-context/index.json':128*1024});
export async function verifiedRootAsset(input){
 const u=new URL(input,document.baseURI),p=rootAssetPath(u),cap=DIRECT_CAPS[p];
 if(!p||!Object.hasOwn(DIRECT_CAPS,p))throw Error('Asset outside direct root pool');
 const pin=await pinnedAsset(u.href);
 if(pin.bytes>cap)throw Error('Pinned root asset cap');
 const r=await fetch(u,{cache:'no-cache',credentials:'same-origin',redirect:'error'});if(!r.ok||!r.body)throw Error('Root asset HTTP '+r.status);
 const length=r.headers.get('content-length');if(length!==null&&(!/^\\d+$/.test(length)||Number(length)!==pin.bytes))throw Error('Root asset length');
 const rd=r.body.getReader(),out=new Uint8Array(pin.bytes);let n=0;
 try{for(;;){const x=await rd.read();if(x.done)break;if(!(x.value instanceof Uint8Array)||n+x.value.length>out.length)throw Error('Root asset cap');out.set(x.value,n);n+=x.value.length}}
 finally{try{await rd.cancel()}catch{}rd.releaseLock()}
 if(n!==pin.bytes||await digest(out)!==pin.sha256)throw Error('Root asset digest changed');
 return new Blob([out],{type:r.headers.get('content-type')||'application/octet-stream'});
}
"""
def patch(stage,bundle):
 T.patch(stage,bundle)
 p=stage/'src/resource-cache.mjs';t=p.read_text()
 t=one(t,r'/\/preview\/lm09-test\/releases\/',r'/\/docs\/research\/Q-259\/demo\/releases\/')
 t=one(t,"const root=new URL('../../../../assets/',edition);","const root=new URL('"+ROOT_ASSETS+"',edition);")
 t=one(t,"registerResource('assetCatalog',",DIRECT+"registerResource('assetCatalog',")
 p.write_text(t)
 p=stage/'src/globe.js';t=p.read_text()
 # Exact JPEG, verified once before decode; retain original pixel operations and original Q252 safe rendering.
 t=one(t,"import {registerResource} from './resource-cache.mjs';","import {registerResource,verifiedRootAsset,decodeImage} from './resource-cache.mjs';")
 t=one(t,"const img=new Image();img.src='"+ROOT_ASSETS+"mars-viking.jpg';await img.decode();","const img=await decodeImage(await verifiedRootAsset('"+ROOT_ASSETS+"mars-viking.jpg'));")
 p.write_text(t)
 p=stage/'src/elevation.js';t=p.read_text();t="import {verifiedRootAsset} from './resource-cache.mjs';\n"+t
 t=one(t,"const r=await fetch('"+ROOT_ASSETS+"mola-height.bin');if(!r.ok)throw Error('MOLA '+r.status);const data=new Uint8Array(await r.arrayBuffer());","const r=await verifiedRootAsset('"+ROOT_ASSETS+"mola-height.bin');const data=new Uint8Array(await r.arrayBuffer());");p.write_text(t)
 p=stage/'src/regional-atlas.js';t=p.read_text();t=one(t,'import {atlasBlobs,','import {verifiedRootAsset,atlasBlobs,')
 t=one(t,"fetch('"+ROOT_ASSETS+"regional-atlas/manifest.json').then(r=>{if(!r.ok)throw Error('manifest');return r.json();})","verifiedRootAsset('"+ROOT_ASSETS+"regional-atlas/manifest.json').then(async r=>JSON.parse(await r.text()))");p.write_text(t)
 p=stage/'src/ice-context.js';t=p.read_text();t="import {verifiedRootAsset} from './resource-cache.mjs';\n"+t
 t=one(t,'export async function loadIceContext(fetchImpl=globalThis.fetch){\n const response=await fetchImpl(ICE_CONTEXT_PATH);\n assert(response.ok,\'Не удалось загрузить справочную карту льда\');\n return parseIceContext(await response.json());\n}',"export async function loadIceContext(){\n const response=await verifiedRootAsset(ICE_CONTEXT_PATH);\n return parseIceContext(JSON.parse(await response.text()));\n}");p.write_text(t)
 p=stage/'src/app.js';t=p.read_text();t=one(t,"a.textContent='Открыть карту Viking';","a.textContent='Открыть текущую справочную карту Viking (не проверенный снимок)';");p.write_text(t)
 p=stage/'index.html';t=p.read_text();t=t.replace('Для вращения планеты и расчёта её возраста включите JavaScript.','Для просмотра рассчитанного архива включите JavaScript.');p.write_text(t)
def wrapper(canonical,generated,end):
 t=(canonical/'index.html').read_text()
 t=t.replace('Living Mars · Q205','Living Mars · исследовательский снимок IX')
 t=one(t,'Q222 · только рассчитанные записи','Исследовательский снимок IX · только готовые записи')
 t=t.replace('Проверить обновление','Перечитать снимок')
 t=t.replace('<span id="release-status"', '<a href="../../../../" style="color:#dbe9f5">Основной сайт</a><span id="release-status"')
 label=f'<span style="flex:1 0 100%;color:#dfdfe0">Собрано {generated} UTC · данные до {end} UTC. Отдельная статическая версия; после конца покрытия показывается последняя готовая запись.</span>'
 t=one(t,'</header><main',label+'</header><main')
 # explicit immutable finite snapshot: switcher rereads same static head, never checks remote pipeline.
 return t.encode()
def build(canonical,root,out):
 req(not out.exists(),'fresh demo destination');p,ds,_=R.validate_store(canonical);req(len(ds)==1,'single immutable research snapshot')
 d0=ds[0];req(d0['sourceCommit']==HEAD,'exact published source pin')
 req(d0['sharedAssets']['files']==R.inv(root/'assets') and sha(pack(R.inv(root/'assets')))==d0['sharedAssets']['bundle'],'root map bytes exact')
 req(d0['researchSourceSha256']['Q-252/safety.py']==sha((root/'docs/research/Q-252/safety.py').read_bytes()),'accepted safe Q252 source')
 out.mkdir(parents=True)
 for name in ('switcher.mjs','policy.json'):shutil.copyfile(canonical/name,out/name)
 generated=d0['generatedUtc'].replace('T',' ').replace('.000Z','');end=dt.datetime.fromtimestamp(d0['coverage']['endUtcMs']/1000,dt.UTC).isoformat(timespec='minutes').replace('T',' ').replace('+00:00','')
 (out/'index.html').write_bytes(wrapper(canonical,generated,end))
 shutil.copytree(canonical/'shared-chunks',out/'shared-chunks')
 old=p['active'];t=out/'releases'/old;shutil.copytree(canonical/'releases'/old,t);(t/'release.json').unlink();patch(t,d0['sharedAssets']['bundle'])
 d=dict(d0);d['researchSourceSha256']=dict(d0['researchSourceSha256']);d['researchSourceSha256']['Q-259/project.py']=sha(P(__file__).read_bytes())
 d['thinProjection']={'schema':'living-mars-research-demo-v1','canonicalEdition':old,'rootBundle':d0['sharedAssets']['bundle'],'rootRelative':ROOT_ASSETS,'finiteSnapshot':True};d['files']=R.inv(t);b=pack(d);i=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(i));(out/'active.json').write_bytes(pack({'schema':p['schema'],'active':i,'previous':None,'retained':[i]}))
 return validate(out,root,canonical)
def validate(demo,root,canonical=None):
 p=R.pointer(demo);req(len(p['retained'])==1 and p['previous'] is None,'single finite pointer');i=p['active'];d=R.read_edition(demo,i)
 req(d['sourceCommit']==HEAD and d['thinProjection']['schema']=='living-mars-research-demo-v1' and d['thinProjection']['rootRelative']==ROOT_ASSETS and d['thinProjection']['finiteSnapshot'] is True,'demo projection shape')
 req(d['researchSourceSha256']['Q-259/project.py']==sha(P(__file__).read_bytes()),'project source pin')
 for n in ('patch.py','safety.py'):req(d['researchSourceSha256']['Q-252/'+n]==sha((root/'docs/research/Q-252'/n).read_bytes()),'accepted safe presentation pin')
 a=R.inv(root/'assets');req(a==d['sharedAssets']['files'] and sha(pack(a))==d['sharedAssets']['bundle']==d['thinProjection']['rootBundle'],'actual root asset pin')
 expected={'active.json','index.html','switcher.mjs','policy.json','releases/'+i+'/release.json'};base='releases/'+i+'/'
 for n,v in d['files'].items():R.leaf(demo/(base+n),v);expected.add(base+n)
 for v in d['sharedChunks'].values():
  n='shared-chunks/'+v['sha256']+'.json.gz';R.leaf(demo/n,v);expected.add(n)
 inv=R.inv(demo);req(set(inv)==expected and len(inv)<FILE_CAP and max(v['bytes'] for v in inv.values())<LEAF_CAP and sum(v['bytes'] for v in inv.values())<CAP,'no extra files/duplicate maps and budget')
 rr=R.rows_of(demo,i);req(len(rr[0])==len(rr[2]),'frame/rollup count')
 req(all(not n.startswith(('assets/','shared-assets/')) and not ('checkpoint' in n and n.endswith('.json') and n.startswith(base+'data/')) for n in inv),'no assets/seed')
 if canonical:
  p0,ds,_=R.validate_store(canonical);d0=ds[0];req(p0['active']==d['thinProjection']['canonicalEdition'] and R.rows_of(canonical,p0['active'])==rr,'exact canonical data')
  req(all(d[k]==d0[k] for k in ('identity','coverage','manifestSha256','sharedAssets','sharedChunks','sourceCommit','generatedUtc')),'no data pin changed')
  for n,v in d0['files'].items():req(d['files'][n]==v or n.endswith(('.mjs','.js','.html','.css')),'only presentation source edits')
  changed=[n for n,v in d['files'].items() if v!=d0['files'][n]]
 else:changed=None
 return {'status':'PASS','source':HEAD,'edition':i,'descriptor':d,'inventory':inv,'inventorySha256':sha(pack(inv)),'files':len(inv),'bytes':sum(v['bytes'] for v in inv.values()),'largest':max(v['bytes'] for v in inv.values()),'rootAssetBytes':sum(v['bytes'] for v in a.values()),'counts':[len(x) for x in rr],'recordRollupsSha256':sha(pack([[k,rr[0][k],rr[2][k]] for k in sorted(rr[0])])),'changedPresentation':changed}
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('canonical','root','out'):p.add_argument(n,type=P)
 a=p.parse_args();print(json.dumps(build(a.canonical.resolve(),a.root.resolve(),a.out.resolve()),indent=2))
