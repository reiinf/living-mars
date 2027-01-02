/** Lossless shape-lane packing of the exact Q274 immutable DAG. No rounding,
 * physics, hidden reconstruction or content invention. Binary is gzip-wrapped
 * and pinned by the existing Q269 transport integrity gates. */
const need=(x,m)=>{if(!x)throw Error(m)};
const te=new TextEncoder,td=new TextDecoder('utf-8',{fatal:true});
const MAX=16_000_000;
class Writer{
 constructor(n=256){this.buf=new Uint8Array(n);this.i=0}
 reserve(n){const k=this.i+n;need(k<=MAX,'codec output bound');if(k>this.buf.length){let b=new Uint8Array(Math.min(MAX,Math.max(k,this.buf.length*2)));b.set(this.buf);this.buf=b}}
 u8(n){this.reserve(1);this.buf[this.i++]=n}
 uint(n){need(Number.isSafeInteger(n)&&n>=0,'unsigned');while(n>=128){this.u8((n%128)|128);n=Math.floor(n/128)}this.u8(n)}
 bytes(b){this.reserve(b.length);this.buf.set(b,this.i);this.i+=b.length}
 finish(){return this.buf.slice(0,this.i)}
}
class Reader{
 constructor(b){this.b=b;this.i=0}
 u8(){need(this.i<this.b.length,'codec truncated');return this.b[this.i++]}
 uint(){let n=0,s=1;for(let i=0;i<8;i++){const q=this.u8();n+=(q&127)*s;need(Number.isSafeInteger(n),'uint range');if(q<128)return n;s*=128}throw Error('uint continuation')}
 bytes(n){need(Number.isSafeInteger(n)&&n>=0&&this.i+n<=this.b.length,'codec span');const v=this.b.subarray(this.i,this.i+n);this.i+=n;return v}
 end(){need(this.i===this.b.length,'codec trailing bytes')}
}
const zig=n=>n>=0?n*2:-n*2-1,unzig=n=>n%2?-(n+1)/2:n/2;
function laneKey(sid,k){return (sid+1)*128+k}
class LaneWriter{
 constructor(){this.w=new Writer;this.prevRef=0;this.prevInt=0;this.bits=new Uint8Array(8);this.temp=new Uint8Array(8);this.dv=new DataView(this.temp.buffer)}
 atom(v,strings){const w=this.w;
  if(v===null){w.u8(0);return}if(v===false){w.u8(1);return}if(v===true){w.u8(2);return}
  if(Array.isArray(v)){need(v.length===1&&Number.isSafeInteger(v[0])&&v[0]>=0,'ref');w.u8(3);w.uint(zig(v[0]-this.prevRef));this.prevRef=v[0];return}
  if(typeof v==='string'){w.u8(4);w.uint(strings.get(v));return}
  need(Number.isFinite(v),'finite atom');
  if(Number.isSafeInteger(v)&&Math.abs(v)<2**49&&!Object.is(v,-0)){w.u8(5);w.uint(zig(v-this.prevInt));this.prevInt=v;return}
  // Preserve all IEEE-754 bits for non-small integers and all nonintegers.
  this.dv.setFloat64(0,v,false);let first=0,last=7;while(first<8&&this.temp[first]===this.bits[first])first++;
  if(first===8){w.u8(6);return}
  while(last>first&&this.temp[last]===this.bits[last])last--;
  // one-byte code encodes interval [first,last]; omitted zero XOR bytes.
  w.u8(7+first*8+last);for(let i=first;i<=last;i++)w.u8(this.temp[i]^this.bits[i]);
  this.bits.set(this.temp);
 }
}
class LaneReader{
 constructor(b){this.r=new Reader(b);this.prevRef=0;this.prevInt=0;this.bits=new Uint8Array(8);this.dv=new DataView(this.bits.buffer)}
 atom(strings){const r=this.r,t=r.u8();switch(t){
 case 0:return null;case 1:return false;case 2:return true;
 case 3:{const n=this.prevRef+unzig(r.uint());need(Number.isSafeInteger(n)&&n>=0,'ref delta');this.prevRef=n;return[n]}
 case 4:{const n=r.uint();need(n<strings.length,'string index');return strings[n]}
 case 5:{const n=this.prevInt+unzig(r.uint());need(Number.isSafeInteger(n)&&Math.abs(n)<2**49,'int delta');this.prevInt=n;return n}
 case 6:return this.dv.getFloat64(0,false);
 default:{const code=t-7,first=code>>3,last=code&7;need(code<64&&first<=last,'xor interval');for(let i=first;i<=last;i++)this.bits[i]^=r.u8();const n=this.dv.getFloat64(0,false);need(Number.isFinite(n),'decoded finite');return n}
 }}
}
export function encodeFragment(x,shapes){
 const order=new Writer,lanes=new Map(),strings=new Map();
 for(const node of x.nodes){const sid=node[0],n=node.length-1;need(Number.isInteger(sid)&&sid>=-1&&sid<shapes.length&&n>=0&&n<128&&(sid===-1||n===shapes[sid].length),'node shape');
 order.uint(sid+1);if(sid===-1)order.uint(n);
 for(let k=1;k<=n;k++){const a=node[k];if(typeof a==='string'&&!strings.has(a))strings.set(a,strings.size);
 const key=laneKey(sid,k);if(!lanes.has(key))lanes.set(key,new LaneWriter);lanes.get(key).atom(a,strings)}
 }
 const {nodes,frames,...tail}=x;const hdr=te.encode(JSON.stringify({tail,frames,strings:[...strings.keys()]})),w=new Writer;w.bytes(te.encode('LMQ281A\n'));w.uint(hdr.length);w.bytes(hdr);w.uint(nodes.length);
 const ord=order.finish();w.uint(ord.length);w.bytes(ord);w.uint(lanes.size);
 for(const [key,lane] of [...lanes.entries()].sort((a,b)=>a[0]-b[0])){const b=lane.w.finish();w.uint(key);w.uint(b.length);w.bytes(b)}return w.finish()
}
export function decodeFragment(bytes,knownShapes,pin){
 need(bytes instanceof Uint8Array&&bytes.length<=MAX,'binary bound');const r=new Reader(bytes);need(td.decode(r.bytes(8))==='LMQ281A\n','binary magic');
 const {tail,frames,strings}=JSON.parse(td.decode(r.bytes(r.uint())));const shapes=tail.shapes??knownShapes;
 need(Array.isArray(shapes)&&shapes.length<128&&Array.isArray(frames)&&Array.isArray(strings)&&strings.every(s=>typeof s==='string'),'binary metadata');
 const count=r.uint(),order=new Reader(r.bytes(r.uint())),nlanes=r.uint(),lanes=new Map();need(count===pin.nodeCount&&frames.length===pin.frameCount&&nlanes<16384,'binary node count');
 for(let i=0;i<nlanes;i++){const k=r.uint(),b=r.bytes(r.uint());need(!lanes.has(k)&&k<16384,'binary lane key');lanes.set(k,new LaneReader(b))}
 r.end();const nodes=new Array(count);
 for(let i=0;i<count;i++){const sid=order.uint()-1;need(sid>=-1&&sid<shapes.length,'binary shape');const n=sid===-1?order.uint():shapes[sid].length;need(n<128,'binary arity');const a=new Array(n+1);a[0]=sid;for(let k=1;k<=n;k++){const l=lanes.get(laneKey(sid,k));need(l,'binary missing lane');a[k]=l.atom(strings)}nodes[i]=a}
 order.end();for(const lane of lanes.values())lane.r.end();
 const {schema,slot,nodeStart,frameStart,...rest}=tail;return {schema,slot,nodeStart,frameStart,nodes,frames,...rest}
}
