/** Compare complete two editions, never infer persistence from unchanged
 * group names alone. Same coordinate must carry exact same full row hash. */
import fs from 'node:fs'; import {gunzipSync} from 'node:zlib';
const [a,b]=process.argv.slice(2),read=d=>({t:JSON.parse(fs.readFileSync(d+'/transport.json')),rows:JSON.parse(gunzipSync(fs.readFileSync(d+'/rows.json.gz')))}),need=(x,m)=>{if(!x)throw Error(m)},DAY=86400000;
const A=read(a),B=read(b),epoch=A.rows[0].ms,mapB=new Map(B.rows.map(r=>[r.ms,r]));
need(A.t.identity===B.t.identity&&A.t.end<B.t.end&&A.rows.length===A.t.rows&&B.rows.length===B.t.rows,'edition identity/advance');
let common=0,commonDaily=0,removed=0,removedDaily=0,removedExample=null;for(const x of A.rows){const y=mapB.get(x.ms);if(y){need(x.utc===y.utc&&x.sha256===y.sha256,'changed common row');common++;if((x.ms-epoch)%DAY===0)commonDaily++}else{removed++;if((x.ms-epoch)%DAY===0)removedDaily++;else removedExample??=x}}
need(!removedDaily&&common&&removed,'exact permanent daily and explicit fine retention');
const key=g=>g.firstUtc+':'+g.lastUtc,groupsB=new Map(B.t.groups.map(g=>[key(g),g])),aNames=new Set(A.t.groups.map(g=>g.file)),bNames=new Set(B.t.groups.map(g=>g.file)),sameGroups=[...bNames].filter(f=>aNames.has(f)),sameShards=B.t.shards.filter(x=>A.t.shards.some(y=>x.file===y.file));
let identicalRanges=0,sameRowsGroups=0;for(const g of A.t.groups){const h=groupsB.get(key(g));if(h){identicalRanges++;const x=A.rows.slice(g.firstIndex,g.lastIndex+1),y=B.rows.slice(h.firstIndex,h.lastIndex+1);if(JSON.stringify(x)===JSON.stringify(y)){sameRowsGroups++;need(g.sha256===h.sha256&&g.file===h.file,'identical rows produced differing stable packet')}}}
const added=B.rows.length-common,sharedBytes=B.t.groups.filter(g=>aNames.has(g.file)).reduce((n,g)=>n+g.bytes,0)+sameShards.reduce((n,g)=>n+g.bytes,0);
console.log(JSON.stringify({status:'PASS',identity:A.t.identity,oldRows:A.rows.length,newRows:B.rows.length,common,commonDaily,removed,removedDaily,removedExample,added,identicalRanges,sameRowsGroups,sharedGroups:sameGroups.length,sharedDailyShards:sameShards.length,sharedBytes,oldGroups:A.t.groups.length,newGroups:B.t.groups.length,sharedFiles:[...sameGroups,...sameShards.map(x=>x.file)]},null,2));
