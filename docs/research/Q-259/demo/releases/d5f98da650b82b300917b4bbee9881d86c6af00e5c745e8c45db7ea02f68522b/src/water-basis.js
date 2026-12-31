// Presentation-only scenario constants. These are not observations at the
// cursor. Do not feed them into world.sample(), the map, or A/B differences.
import {HYDROLOGY_SITES,initialHydrology} from './static-constants.js';
const roman={'climate-v4':'IV','climate-v5':'V','climate-v6':'VI','climate-v7':'VII','climate-v8':'VIII','climate-v9':'IX'};
export function waterBases(spec){
 if(!Array.isArray(spec?.chapters))return Object.freeze({});
 const rule=spec.chapters.find(c=>Object.hasOwn(roman,c?.engine));
 if(!rule||!Number.isInteger(rule.fromDay)||rule.fromDay<0||(rule.engine==='climate-v9'&&(rule.fromDay!==0||spec.chapters.length!==1||spec.historyRevision!=='coupled-water-genesis-v1')))return Object.freeze({});
 return Object.freeze(Object.fromEntries(Object.entries(HYDROLOGY_SITES).map(([id,profile])=>{
  const {ice,liquid,vapor}=initialHydrology(id);
  return [id,Object.freeze({ice,liquid,vapor,total:ice+liquid+vapor,salt:profile.saltKgM2,
    rule:roman[rule.engine],fromDay:rule.fromDay})];
 })));
}
// A legacy area proxy, if positive, cannot be contradicted by a zero-mass
// assumption for a *different* model. Neither the area nor these defaults
// establish an actual mass of liquid, vapour or pore ice on an early date.
export function startingGates(basis,site){
 if(!basis||!site)return [null,null,null,null];
 const dry=site.water===0&&site.life===0;
 return [basis.total>0,dry?basis.liquid>0:null,dry?basis.liquid>0:null,site.life===0?false:null];
}
