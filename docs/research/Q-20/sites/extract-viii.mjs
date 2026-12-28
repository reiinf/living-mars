/** Read-only canonical VIII evaluation at Earth-model-day ages (not sols). */
import fs from 'node:fs'; import path from 'node:path'; import { pathToFileURL } from 'node:url'; import {createHash} from 'node:crypto';
const [repo,dest]=process.argv.slice(2);if(!repo||!dest)throw Error('node extract-viii.mjs <pinned-repo> <out.json>');
const src=path.resolve(repo),load=fn=>import(pathToFileURL(path.join(src,fn)));
const {SITES,DAY,createWorld}=await load('src/world.js'),{HYDROLOGY_SITES}=await load('src/hydrology.js'),raw=fs.readFileSync(path.join(src,'data/world.json'));
const worldSha=createHash('sha256').update(raw).digest('hex');if(worldSha!=='8b0f7ed92293e302c4043274cfc7cd7d2d667757f5d4dbbe24f16b58eb96214b')throw Error('VIII hash');
const spec=JSON.parse(raw),w=createWorld(spec),picks=new Set([0,1,7,30,45,65,100,365,687,1585]);
const result={schema:'q20-viii-site-replay-v1',worldSha,engine:spec.chapters[0].engine,referenceHead:'32d8471f6f6bec379ed994047895d3c48f7d0b22',epoch:spec.epoch,modelStep_s:DAY/1000,
 samplesNote:'Earth-day model ages, instantaneous stocks and forcing. Not elapsed calendar time or new canon.',
 domainNote:'RECTANGULAR P/T overlap is an optimistic necessary condition ONLY (Hudson warm CO2 glass beads, marginal extents 294–5899 Pa, 248.4–261.3 K; NOT all P/T combinations observed). T is the VIII bulk ground proxy, NOT an ice-front measurement.',
 sites:SITES.map(s=>({id:s.id,lat:s.lat,lon:s.lon,columnArea_m2:1,profile:HYDROLOGY_SITES[s.id],snapshots:[],screen:{ages:[0,687],numberOfIntegerSamples:688,pIn:0,tIn:0,bothIn:0,bothAndSolidOnly:0}}))};
for(let age=0;age<=1585;++age){if(age>687&&!picks.has(age))continue;const a=w.sample(w.epoch+age*DAY);if(a.daily.engine!=='climate-v8')throw Error('not VIII');
 a.hydrology.sites.forEach((s,i)=>{const d=s.diagnostics,rec=result.sites[i],P=d.localPressureMbar*100,T=s.groundTempC+273.15,p=P>=294&&P<=5899,t=T>=248.4&&T<=261.3;
 if(Math.abs(s.ice+s.liquid+s.vapor-rec.profile.iceKgM2)>1e-10)throw Error('finite water');
 if(age<=687){const v=rec.screen;v.pIn+=p;v.tIn+=t;v.bothIn+=p&&t;v.bothAndSolidOnly+=p&&t&&s.liquid===0&&s.ice>0;}
 if(picks.has(age))rec.snapshots.push({age,altitudeM:d.altitudeM,localP_Pa:P,ground_T_K:T,environment_T_K:d.localTempC+273.15,meltOnset_K:d.meltPointC+273.15,pH2O_Pa:d.vaporPartialMbar*100,ice:s.ice,liquid:s.liquid,vapor:s.vapor});});}
fs.writeFileSync(dest,JSON.stringify(result,null,2)+'\n');
