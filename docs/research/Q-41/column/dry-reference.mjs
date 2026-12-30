// Independent run of Q39's own update, not Q41's energy update.
import {model,SOL} from '../../Q-39/vertical/model.mjs';
const m=model({weights:[1],surfaceCapacity:40000,deepCapacity:200000,deepConductance:.5,convection:false,dt:120});
console.log(JSON.stringify(m.run([195,190,200],0,SOL,45,180,90)));
