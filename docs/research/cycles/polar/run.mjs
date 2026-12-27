import {native,replay,frozen} from './experiment.mjs';
const world=await native(process.argv[2]);
const cases={};
for(const day of [0,45,365,3652]){
  for(const transport of [.35,1,1.8])cases['day'+day+' D'+transport]=frozen(world.sample(day),{day,transport});
}
cases['modern eccentric']=frozen(world.sample(0),{day:0,orbit:'eccentric'});
for(const v of [
  ['different orbit',{orbit:'eccentric'}],['half capacity',{capacity:1e6}],['higher opacity',{highTau:.8}],['low opacity',{highTau:.265}],['no seasons',{seasons:false}],
  ['half-step',{stepDays:.5}],['low frost albedo',{frostAlbedo:.4}]]){
  cases[v[0]]=frozen(world.sample(3652),{day:3652,transport:.35,...v[1]});
}
const coupled={};
for(const [id,config] of Object.entries({
  'no phase':{phase:false}, 'nominal air':{backPressure:'air'},'nominal air+caps':{},
  'weak air':{transport:.35,backPressure:'air'},'weak air+caps':{transport:.35},
  'weak step 0.5':{transport:.35,stepDays:.5},'weak no seasons':{transport:.35,seasons:false}
})){coupled[id]=replay(world,config);}
console.log(JSON.stringify({referenceVersion:world.version,standalone:cases,fromGenesis:coupled},null,2));
