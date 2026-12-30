import {geometry,DAY,YEAR} from '../Q-11/carbon/twolayer.mjs';
// Retain actual Q11 modern orbital daily geometry; point latitudes evaluated by Python.
console.log(JSON.stringify({stepSeconds:DAY,rows:Array.from({length:YEAR},(_,i)=>geometry(i+.5,'modern'))},null,2));
