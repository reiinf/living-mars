// Q-02: local reproducible CLI. Reads the published config once; writes NOTHING.
import {readFileSync} from 'node:fs';
import {createWorld} from '../src/world.js';
import {energyDiagnostic,greyEquilibriumK,stepEnergyScenario,scalePatchToPlanet,iceMeltCeiling} from '../src/energy.js';
const w=createWorld(JSON.parse(readFileSync(new URL('../data/world.json',import.meta.url))));
const at='2026-12-26T06:29:05.000Z',s=w.sample(Date.parse(at)),q=energyDiagnostic(s);
console.log('Архив мира:',at,s.daily.engine,{tempC:s.temp, ...q.model});
console.log('Справочная геометрия, не вклад в ΔT:',q.shortwave);
const base={irradianceWm2:586.2,bondAlbedo:.25,irAbsorptivity:.15,areaHeatCapacityJm2K:400_000,maxReleaseWm2:5};
const t0=greyEquilibriumK(base);
const rows=[
  ['H0: без источника',0,{}],
  ['Конечные 8.64 МДж/м²',8_640_000,{}],
  ['Тот же запас, ёмкость ×2',8_640_000,{areaHeatCapacityJm2K:800_000}],
  ['Тот же свет, A=0.26',0,{bondAlbedo:.26}],
  ['Тот же свет, A=0.23',0,{bondAlbedo:.23}],
  ['Чувствительность ИК, ε=0.50',0,{irAbsorptivity:.5}]];
console.log('ОФЛАЙН: отдельные однородные сферы, не прогноз мира. Начальная T всех примеров:',t0,'K');
console.table(rows.map(([label,stock,overrides])=>{
  const p={...base,...overrides}, values={сценарий:label};let state={surfaceK:t0,reservoirJm2:stock};
  for(let day=1;day<=365;day++){
    state=stepEnergyScenario(state,p,86_400).state;
    if ([1,20,60,365].includes(day)) values['K, сутки '+day]=state.surfaceK.toFixed(3);
  }
  return values;
}));
console.log('Отдельное условное пятно 100 км² при 100 Вт/м²:',
  scalePatchToPlanet({reservoirJ:1e12,heatedAreaM2:1e8,localExcessWm2:100}));
console.log('Отдельная верхняя оценка таяния для 1 МДж/м² УЖЕ у льда, не прямая инсоляция:',
  iceMeltCeiling({availableAtIceJm2:1e6,iceKgM2:8,iceK:253.15,meltK:273.15,specificHeatIceJkgK:2_000,latentFusionJkg:334_000,liquidPermitted:true}));
