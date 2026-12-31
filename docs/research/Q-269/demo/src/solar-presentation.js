import {sunlight} from './solar.js';
export const MEAN_MARS_SOLAR_WM2=586.2;
const validCoordinate=(lat,lon)=>Number.isFinite(lat)&&Math.abs(lat)<=90&&Number.isFinite(lon);
export function incidentSolarPotential(lat,lon,sun){
  if(!validCoordinate(lat,lon)||!validCoordinate(sun?.lat,sun?.lon))throw Error('Некорректная солнечная геометрия химической диагностики');
  const incidence=Math.max(0,sunlight(lat,lon,sun));
  return {upperWm2:MEAN_MARS_SOLAR_WM2*incidence,meanDistanceWm2:MEAN_MARS_SOLAR_WM2,
    incidence,surfaceWm2:null,poreWm2:null,usableWm2:null};
}
