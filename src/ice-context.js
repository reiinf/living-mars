// Observation-only ice context. These data describe actual Mars, not our evolving world.
// A mapped ice-related geologic unit is neither a live frost detection nor available water mass.
const unit=(code,unit,label,detail)=>Object.freeze({code,unit,label,detail});
export const ICE_UNITS=Object.freeze({
 1:unit(1,'lApc','Северный остаточный водяной лёд','Позднеамазонская шапка: остаточный H₂O-лёд, пылевые остатки. Граница на геологической карте, не текущий сезонный край.'),
 2:unit(2,'lApc','Южный остаточный лёд, главным образом CO₂','Позднеамазонская шапка: остаточный лёд, в основном CO₂. Не карта сегодняшнего сухого льда или его толщины.'),
 3:unit(3,'Apu','Полярные слоистые водно-ледовые отложения','Амазонские нерасчленённые полярные отложения: H₂O-лёд с пылью и местными замёрзшими песчаными слоями.'),
 4:unit(4,'Ap','Амазонские ледосодержащие полярные отложения','Интерпретация карты: преимущественно H₂O-лёд с минеральными примесями.'),
 5:unit(5,'Hp','Гесперийские ледосодержащие полярные отложения','Интерпретация по диэлектрической проницаемости: водно-ледовые пласты под тонким изменённым покровом.'),
 6:unit(6,'Hpu','Гесперийские смешанные ледово-минеральные отложения','Интерпретация карты: смесь водяного льда и минеральных частиц, не чистый доступный лёд.'),
 7:unit(7,'Hpe','Ледосодержащие полярные структуры','Возможное криовулканическое, осадочное или вулканическое происхождение; ледосодержание интерпретируется, не измеряется этой картой.'),
 8:unit(8,'ANa','Древние ледосодержащие материалы у склонов','Интерпретация карты: переработанные ледосодержащие амазонские материалы и древние горные породы; не сплошной пласт доступной воды.')
});
export const ICE_CONTEXT_PATH='./assets/ice-context/index.json';
const finite=Number.isFinite,integer=Number.isInteger;
function assert(ok,message){if(!ok)throw new Error(message);}
const validNumber=x=>finite(x)&&x>=0&&x<=100;
function validateGrid(g,w,h,deg){
 assert(g?.width===w&&g.height===h&&g.cellDeg===deg&&g.west===-180&&g.north===90,
   'Некорректная географическая сетка справочных данных');
}
function parsePolar(p){
 validateGrid(p,1440,720,.25);
 assert(Array.isArray(p.rows)&&p.rows.length===p.height,'Некорректные строки ледяной карты');
 const codes=new Uint8Array(p.width*p.height),counts=new Array(9).fill(0);
 for(let y=0;y<p.height;y++){
   const row=p.rows[y];assert(Array.isArray(row)&&row.length%3===0,'Некорректный RLE ледяной карты');
   let last=0;
   for(let i=0;i<row.length;i+=3){
     const [a,b,c]=row.slice(i,i+3);
     assert(integer(a)&&integer(b)&&integer(c)&&a>=last&&b>a&&b<=p.width&&Object.hasOwn(ICE_UNITS,c),
       'Некорректный диапазон ледяной карты');
     codes.fill(c,y*p.width+a,y*p.width+b);
     counts[c]+=b-a;last=b;
   }
 }
 counts[0]=codes.length-counts.reduce((sum,c)=>sum+c,0);
 assert(Array.isArray(p.counts)&&p.counts.length===counts.length&&counts.every((n,i)=>n===p.counts[i]),
  'Проверка количества ячеек ледяной карты не пройдена');
 return {...p,codes};
}
function parseWater(w){
 validateGrid(w,72,36,5);
 assert(w.smoothingDeg===10&&Array.isArray(w.values)&&w.values.length===2592,
   'Некорректная карта GRS');
 const length=w.width*w.height,wtPct=new Float64Array(length).fill(-1),
 sigmaWtPct=new Float64Array(length).fill(-1),sigmaWithCorrectionWtPct=new Float64Array(length).fill(-1);
 let valid=0;
 for(let i=0;i<length;i++){
   const v=w.values[i];if(v===null)continue;
   assert(Array.isArray(v)&&v.length===3&&v.every(validNumber),'Некорректное значение карты GRS');
   [wtPct[i],sigmaWtPct[i],sigmaWithCorrectionWtPct[i]]=v;valid++;
 }
 assert(valid===w.validCells,'Проверка количества ячеек карты GRS не пройдена');
 return {...w,wtPct,sigmaWtPct,sigmaWithCorrectionWtPct};
}
export function parseIceContext(raw){
 assert(raw?.schema===1,'Неизвестный формат справочной карты льда');
 return {schema:1,polar:parsePolar(raw.polar),water:parseWater(raw.water)};
}
export async function loadIceContext(fetchImpl=globalThis.fetch){
 const response=await fetchImpl(ICE_CONTEXT_PATH);
 assert(response.ok,'Не удалось загрузить справочную карту льда');
 return parseIceContext(await response.json());
}
const wrapLon=lon=>((lon+180)%360+360)%360-180;
function cell(grid,lat,lon){
 // Cell-centre raster, half-open bins, with the exact poles clamped to end cells.
 // Handle longitude wrapping without assuming an observation exists on a pole.
 assert(finite(lat)&&finite(lon)&&lat>=-90&&lat<=90,'Некорректные координаты наблюдения льда');
 const x=Math.min(grid.width-1,Math.floor((wrapLon(lon)+180)/grid.cellDeg)),
 y=Math.min(grid.height-1,Math.floor((90-lat)/grid.cellDeg));
 return {i:y*grid.width+x,centerLat:90-(y+.5)*grid.cellDeg,centerLon:-180+(x+.5)*grid.cellDeg};
}
export function iceContextAt(data,lat,lon){
 const a=cell(data.polar,lat,lon),b=cell(data.water,lat,lon);
 const c=data.polar.codes[a.i],v=data.water.wtPct[b.i];
 return {polar:c?{...ICE_UNITS[c],centerLat:a.centerLat,centerLon:a.centerLon,cellDeg:data.polar.cellDeg}:null,
   waterEquivalent:v>=0?{wtPct:v,sigmaWtPct:data.water.sigmaWtPct[b.i],
     sigmaWithCorrectionWtPct:data.water.sigmaWithCorrectionWtPct[b.i],
     centerLat:b.centerLat,centerLon:b.centerLon,cellDeg:data.water.cellDeg,smoothingDeg:data.water.smoothingDeg}:null};
}
