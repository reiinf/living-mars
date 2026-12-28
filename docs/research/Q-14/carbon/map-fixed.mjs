import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {fixed,getCSV} from './fixed.mjs';
import {gunzipSync} from 'node:zlib';
const here=path.dirname(fileURLToPath(import.meta.url)),file=['../surface/coarse-derived.json','../mars-q14-surface/coarse-derived.json'].flatMap(x=>[x,x+'.gz']).map(x=>path.join(here,x)).find(x=>fs.existsSync(x));
const raw=file.endsWith('.gz')?gunzipSync(fs.readFileSync(file)):fs.readFileSync(file),data=JSON.parse(raw),map=data.maps.fig3Composite;
export function mapHook(x){
 const z=map.bands.find(b=>b.latCenter===x.lat)?.stats.main;
 if(!z||!Number.isFinite(z.mean))return {};
 return{bareAlbedo:z.coverage*z.mean+(1-z.coverage)*x.bareAlbedo};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const a=fixed(getCSV(),{baseline:{},coarseSurface:{surfaceOptics:mapHook}},{lw:false});
 console.log(JSON.stringify({...a,mapSource:{sha256:createHash('sha256').update(raw).digest('hex'),doi:data.sourceDOI,authorPDFsha256:data.pdfSHA256,sourceMap:'Figure 3, not native data; approximate atmosphere-corrected A45-like hemispheric surface, source epoch MY26–30',warnings:data.warning,aggregation:'known 5deg zonal area-weighted mean; unknown area explicitly retains baseline Q13; common zonal dust, nonlinear spatial mixing approximated',annualInsolationWeighted:map.annualInsolationWeighted}},null,2));
}
