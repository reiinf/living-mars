import {native,replay} from './experiment.mjs';
const world=await native(process.argv[2]),rows=[];
for(const [id,config] of Object.entries({
  'control no phase':{phase:false}, 'nominal air':{backPressure:'air'},
  'weak air':{transport:.35,backPressure:'air'},'weak air+caps':{transport:.35}
})){rows.push({id,...replay(world,{horizonDays:36525,...config})});}
console.log(JSON.stringify({referenceVersion:world.version,rows},null,2));
