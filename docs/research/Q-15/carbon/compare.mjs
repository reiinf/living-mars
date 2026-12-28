import {makePrepare,sourceSHA} from './adapter.mjs';
import {fixedBudget,getRows} from './fixed-budget.mjs';
console.log(JSON.stringify({sourceVerticalSHA:sourceSHA,nStreams:8,seedRatio:.004,beamMode:'table',fallbackMinMu:.01,...fixedBudget(getRows(),{old:{},new:{prepare:makePrepare()}},{stride:1})},null,2));
