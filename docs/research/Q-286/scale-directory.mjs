/** Deterministic metadata stress only, no invented physical records. Use
 * actual group descriptor shapes and observed day-group sizes as templates,
 * create unique synthetic identifiers and coordinates at intended horizon.
 * Measures metadata capacity, not full-world memory or late physics. */
import fs from 'node:fs'; import {gzipSync} from 'node:zlib'; import {createHash} from 'node:crypto';
const T=JSON.parse(fs.readFileSync(process.argv[2])),DAY=86400000,epoch=T.groups[0].firstModel,old=T.groups.filter(g=>g.frameCount<=20),minute=T.groups.filter(g=>g.frameCount>20),sha=s=>createHash('sha256').update(s).digest('hex');
const sizes=g=>({raw:Buffer.byteLength(JSON.stringify(g)),gzip:gzipSync(Buffer.from(JSON.stringify(g)),{level:9}).length}),cases=[];
for(const days of [262,1000,10000,36525]){let groups=[],shards=[],i=0,rawPayload=0,records=0;
 for(let d=0;d<days;d+=20){const n=Math.min(20,days-d),a=old[(d/20)%old.length],firstModel=epoch+d*DAY,lastModel=firstModel+(n-1)*DAY,id=a=>Math.floor((a-epoch)/(128*DAY)),h=sha('group/'+days+'/'+d),dailyIds=[];for(let j=id(Math.max(epoch,firstModel-30*DAY));j<=id(lastModel);j++)dailyIds.push(j);
  const x={...a,index:i++,file:'record-'+h+'.bin',sha256:h,firstModel,lastModel,firstUtc:Math.floor(T.start+d*DAY/30),lastUtc:Math.floor(T.start+(d+n-1)*DAY/30),firstIndex:records,lastIndex:records+n-1,frameCount:n,dailyIds};records+=n;groups.push(x);rawPayload+=x.rawBytes}
 for(const a of minute){const h=sha('minute/'+days+'/'+a.index),d=Math.floor((days-1)/128);groups.push({...a,index:i++,file:'record-'+h+'.bin',sha256:h,firstIndex:records,lastIndex:records+a.frameCount-1,dailyIds:[Math.max(0,d-1),d]});records+=a.frameCount;rawPayload+=a.rawBytes}
 for(let d=0;d<days;d+=128){const n=Math.min(128,days-d),a=T.shards[(d/128)%T.shards.length],h=sha('shard/'+days+'/'+d);shards.push({...a,id:d/128,file:'daily-'+h+'.bin',sha256:h,first:epoch+d*DAY,last:epoch+(d+127)*DAY,count:[n,n,n]})}
 const fake={...T,groups,shards,rows:records},pin=sizes(fake),base=sizes({boot:T.boot});
 cases.push({days,groups:groups.length,shards:shards.length,coordinateRecordsInBoot:0,bootBytes:T.boot.bytes,directoryRaw:pin.raw,directoryGzip:pin.gzip,metadataGzipIncludingBoot:pin.gzip+T.boot.bytes,templateResidentRawBytesIfAllLoaded:rawPayload,synthetic:true})
}
if(cases.some(x=>x.directoryGzip>800000))throw Error('directory budget');console.log(JSON.stringify({status:'PASS',source:'Q286 actual descriptor templates, synthetic unique hashes, no physical extrapolation',actual:sizes(T),cases},null,2));
