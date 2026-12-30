import {geometry,DAY,YEAR} from '../Q-11/carbon/twolayer.mjs';
// Actual frozen orbital geometry; exact daily point-average sunlight at representative latitudes.
// It is TOA incident energy only, not delivered surface heat.
function sun(lat,g){
 const p=lat*Math.PI/180,x=Math.sin(p)*Math.sin(g.decl),y=Math.cos(p)*Math.cos(g.decl);
 const h=Math.acos(Math.max(-1,Math.min(1,-x/y)));
 return g.S/Math.PI*(h*x+y*Math.sin(h));
}
const rows=Array.from({length:YEAR},(_,i)=>{
 const g=geometry(i+.5,'modern');return {day:i,ls:g.ls,toa80:sun(80,g),toa85:sun(85,g),toa87:sun(87,g)}
});
console.log(JSON.stringify({stepSeconds:DAY,rows},null,2));
