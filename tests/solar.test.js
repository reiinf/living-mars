import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {project} from '../src/globe.js';
import {SOL_MS,solarAt,localSolarTime,sunlight,unproject,estimateTemperature,wrapLongitude} from '../src/solar.js';
import {heightAt,heightColor,HEIGHT_W,HEIGHT_H} from '../src/elevation.js';
const epoch=Date.parse('2026-12-25T17:18:24.945Z'),near=(a,b,eps=1e-8)=>assert(Math.abs(a-b)<eps,a+' vs '+b);
test('solar phase is deterministic, solar day is 24h39m35s and longitude travels west',()=>{
 assert.equal(SOL_MS,88775000);
 const a=solarAt(epoch,epoch),b=solarAt(epoch,epoch+SOL_MS*.25),c=solarAt(epoch,epoch+SOL_MS*.5),d=solarAt(epoch,epoch+SOL_MS);
 near(wrapLongitude(b.lon-a.lon),-90);near(Math.abs(wrapLongitude(c.lon-a.lon)),180);near(d.lon,a.lon);assert.equal(d.sol,2);
 near(localSolarTime(a.lon,a),12);near(localSolarTime(a.lon+90,a),18);near(localSolarTime(a.lon+180,a),0);
 near(sunlight(a.lat,a.lon,a),1);near(sunlight(-a.lat,a.lon+180,a),-1);
 assert.deepEqual(solarAt(epoch,epoch+.21*SOL_MS),solarAt(epoch,epoch+.21*SOL_MS));
});
test('light is fixed in geographic coordinates despite turn of the camera',()=>{
 const sun=solarAt(epoch,epoch+SOL_MS*.071),lat=24,lon=-109,fixed=sunlight(lat,lon,sun);
 for(const [tilt,yaw] of [[0,0],[.2,-1.3],[-.8,2.1],[1.3,-2.5]]){
 const normal=project(lat,lon,tilt,yaw),light=project(sun.lat,sun.lon,tilt,yaw);
 near(normal.reduce((n,x,i)=>n+x*light[i],0),fixed);
 if(normal[2]>=0){const inverse=unproject(normal[0],normal[1],tilt,yaw);near(inverse.lat,lat);near(wrapLongitude(inverse.lon-lon),0);}
 }
 assert.equal(unproject(1.01,0,0,0),null);
});
test('approximate temperatures use the same local light and actual global snapshot, not world mutation',()=>{
 const state=Object.freeze({temp:-63,pressure:6.36}),sun=solarAt(epoch,epoch);
 const noon=estimateTemperature(state,0,sun.lon,sun),night=estimateTemperature(state,0,sun.lon+180,sun),n=estimateTemperature(state,76,sun.lon,sun);
 assert(noon.temperature>night.temperature);assert(noon.temperature>n.temperature);assert.equal(noon.phase,'day');assert.equal(night.phase,'night');
 near(noon.temperature,noon.base+noon.latitudePart+noon.lightPart);assert(estimateTemperature({temp:-63,pressure:180},0,sun.lon,sun).amplitude<noon.amplitude);
 assert.equal(state.temp,-63);assert.equal(state.pressure,6.36);
});
test('official coarse MOLA grid is oriented and measured in metres above the areoid',()=>{
 const grid=fs.readFileSync(new URL('../assets/mola-height.bin',import.meta.url));assert.equal(grid.length,HEIGHT_W*HEIGHT_H);
 const olympus=heightAt(grid,18.4,-134),hellas=heightAt(grid,-42.4,70.5);
 assert(olympus>17000&&olympus<21134);assert(hellas<-5000&&hellas>-8068);
 near(heightAt(grid,0,180),heightAt(grid,0,-180));assert(Number.isFinite(heightAt(grid,90,0)));
 assert.notDeepEqual(heightColor(hellas),heightColor(olympus));assert.deepEqual(heightColor(-8000),[37,63,112]);
});
