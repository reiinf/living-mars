/* Embedded by the producer. This is the first draw into the ordinary #globe
 * canvas. The small mip is sampled from the pinned Viking photograph. No world
 * state, climate, weather, forecast, or chart samples are synthesized here. */
(async function firstFrame(config){
 const root=document.documentElement,$=x=>document.getElementById(x),set=(id,s)=>{const e=$(id);if(e&&e.textContent!==s)e.textContent=s;},two=x=>String(x).padStart(2,'0'),R=Math.PI/180,T=2*Math.PI,clamp=x=>Math.max(0,Math.min(1,x));
 const sha=async t=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(t))),b=>b.toString(16).padStart(2,'0')).join('');
 const pin=$('q317-bootstrap-data'),ck=$('q322-clock'),im=$('q318-reference'),c=$('globe'),scope=$('scope');
 if(!pin||!ck||!im||!c||!scope)return;
 function ready(){return root.dataset.ready==='true'||root.dataset.ready==='limited'}
 function genuine(){return ready()||Number(c.dataset.renderSerial)>0||root.dataset.q321Globe==='early'||root.dataset.q321Globe==='live'}
 const auth=window.q323HeadAuth??Promise.all([sha(pin.textContent),sha(ck.textContent)]),mipReady=im.decode().catch(()=>null);
 const [pDigest,kDigest]=await auth;
 if(pDigest!==config.samplePin||kDigest!==config.clockPin||pDigest!==pin.dataset.sha256||kDigest!==ck.dataset.sha256)return;
 const p=JSON.parse(pin.textContent),k=JSON.parse(ck.textContent);if(p.rowSha256!==config.row||k.descriptor!==p.descriptorSha256||k.identity!==p.identity||k.utc!==p.utcMs||k.model!==p.modelMs||k.endUtc!==p.coverage.endUtcMs||k.endModel!==p.coverage.endModelMs||k.deltas.length%2||k.deltas.length>6000)return;
 let utc=k.utc,model=k.model;const rows=[[utc,model]];for(let i=0;i<k.deltas.length;i+=2){const u=k.deltas[i],m=k.deltas[i+1];if(!Number.isSafeInteger(u)||u<1||u>60000||!Number.isSafeInteger(m)||m<1)return;utc+=u;model+=m;rows.push([utc,model]);}if(utc!==k.endUtc||model!==k.endModel)return;
 root.dataset.q323Own='true';
 const valid=n=>Number.isSafeInteger(n)&&n>=p.utcMs&&n>=Date.parse(p.generatedUtc);
 function at(now){let lo=0,hi=rows.length;while(lo+1<hi){const j=(lo+hi)>>1;if(rows[j][0]<=now)lo=j;else hi=j}return rows[lo]}
 const stamp=new Intl.DateTimeFormat('ru-RU',{day:'2-digit',month:'2-digit',year:'numeric',hour:'2-digit',minute:'2-digit'}),epoch=p.coverage.startModelMs;
 const pose=ms=>{const sun=solarAt(epoch,ms),previous=Number(c.dataset.q323Yaw);return {...sun,yaw:c.dataset.q323Pin===String(p.utcMs)&&Number.isFinite(previous)?previous:wrapLongitude(sun.lon+38)}};
 const geo=(a,b)=>Math.abs(a).toFixed(1)+'° '+(a>=0?'С':'Ю')+'  /  '+Math.abs(b).toFixed(1)+'° '+(b>=0?'В':'З');
 const rot=()=>{if(genuine())return;const on=!matchMedia('(prefers-reduced-motion: reduce)').matches;set('rotate-icon',on?'Ⅱ':'▷');set('rotate-text',on?'Пауза':'Вращать');const a=$('rotate');if(a){a.setAttribute('aria-pressed',String(on));a.title=on?'Остановить вращение':'Продолжить вращение'}};rot();
 function hide(){delete root.dataset.q323Shell;delete root.dataset.q323Disk;delete c.dataset.q323Yaw;delete c.dataset.q323Pin;delete root.dataset.q322Shell}
 let last='',mip=null;
 function paint(row,cam){
  if(genuine()||!mip||!valid(Date.now()))return;const rect=scope.getBoundingClientRect();if(!(rect.width>1&&rect.height>1))return;
  const scale=Math.min(devicePixelRatio||1,570/Math.max(rect.width,rect.height)),w=Math.max(1,Math.round(rect.width*scale)),h=Math.max(1,Math.round(rect.height*scale)),key=[w,h,row[1]].join(':');if(key===last)return;
  const r=Math.min(rect.width*.447,rect.height*.45)*w/rect.width,yaw=cam.yaw*R,b=9*R,ct=Math.cos(b),st=Math.sin(b),la=cam.lat*R,dl=cam.lon*R-yaw,sx=Math.cos(la)*Math.sin(dl),sy=Math.sin(la)*ct-Math.cos(la)*Math.cos(dl)*st,sz=Math.sin(la)*st+Math.cos(la)*Math.cos(dl)*ct;
  const ctx=c.getContext('2d',{alpha:true});if(!ctx)return;const frame=ctx.createImageData(w,h),out=frame.data,source=mip.data,mw=mip.width,mh=mip.height;
  for(let j=Math.max(0,Math.floor(h/2-r));j<Math.min(h,Math.ceil(h/2+r));j++){const y=(h/2-j-.5)/r;if(Math.abs(y)>=1)continue;const half=r*Math.sqrt(1-y*y);
   for(let i=Math.max(0,Math.floor(w/2-half));i<Math.min(w,Math.ceil(w/2+half));i++){const x=(i+.5-w/2)/r,rr=x*x+y*y;if(rr>=1)continue;const z=Math.sqrt(1-rr),lat=Math.asin(Math.max(-1,Math.min(1,y*ct+z*st))),a=Math.atan2(x,z*ct-y*st);
    const u=((.5+(a+yaw)/T+1)%1)*mw,v=Math.min(mh-1,Math.max(0,(.5-lat/Math.PI)*mh)),ix=u|0,iy=v|0,fx=u-ix,fy=v-iy,k0=(iy*mw+ix)*4,k1=ix===mw-1?k0-(mw-1)*4:k0+4,off=iy<mh-1?mw*4:0,
     incidence=x*sx+y*sy+z*sz,pos=Math.max(0,incidence),light=.14+.08*clamp((incidence+.10)/.10)+.84*Math.sqrt(pos),haze=Math.pow(1-z,3.8)*(.06+.42*pos),k=(j*w+i)*4;
    for(let n=0;n<3;n++){const q0=source[k0+n]+(source[k1+n]-source[k0+n])*fx,q1=source[k0+off+n]+(source[k1+off+n]-source[k0+off+n])*fx;out[k+n]=(q0+(q1-q0)*fy)*light+(n===0?183:n===1?82:38)*haze}out[k+3]=(1-Math.sqrt(rr))*r*255;
   }
  }
  if(genuine()||!valid(Date.now()))return;if(c.width!==w)c.width=w;if(c.height!==h)c.height=h;ctx.putImageData(frame,0,0);last=key;c.dataset.q323Yaw=String(cam.yaw);c.dataset.q323Pin=String(p.utcMs);root.dataset.q323Disk='painted';
 }
 function syncCaption(){if(ready()||root.dataset.staticFrame||!valid(Date.now()))return;const expired=Date.now()>k.endUtc;set('archive-time','ДЕНЬ '+two(p.s.day+1)+' · '+stamp.format(p.utcMs));set('epoch-label',expired?'ПОСЛЕДНЯЯ ДОСТУПНАЯ ЗАПИСЬ':'ТЕКУЩАЯ ЭПОХА');set('mode-label',expired?'ПОСЛЕДНИЙ КАДР':'СЕЙЧАС');set('world-moment','ДЕНЬ '+two(p.s.day+1)+' · '+(expired?'ПОСЛЕДНИЙ КАДР':'СЕЙЧАС'))}
 window.q323SyncCaption=syncCaption;
 function update(){
  if(ready()){delete root.dataset.q323Disk;delete window.q323SyncCaption;return false}const now=Date.now();if(!valid(now)){hide();last='';return true}
  root.dataset.q323Shell='verified';const row=at(now),cam=pose(row[1]);
  if(!genuine()){rot();set('sun-clock','СОЛ '+two(cam.sol)+' · '+solarTimeText(localSolarTime(cam.yaw,cam)));set('coord',geo(9,cam.yaw));paint(row,cam)}
  // Dynamic metrics remain the last verified observation, not an invented
  // interpolation. Only the time of this observation is displayed beside it.
  syncCaption();
  return true;
 }
 update();await mipReady;
 if(!genuine()&&im.naturalWidth===config.width&&im.naturalHeight===config.height){
  const off=document.createElement('canvas');off.width=im.naturalWidth;off.height=im.naturalHeight;const g=off.getContext('2d',{willReadFrequently:true});g.drawImage(im,0,0);mip=g.getImageData(0,0,off.width,off.height);off.width=off.height=1;
  for(let i=0;i<mip.data.length;i+=4){const d=mip.data,l=.31*d[i]+.56*d[i+1]+.13*d[i+2];for(let n=0;n<3;n++)d[i+n]=((.75*d[i+n]+.25*l-74)*1.1+74)*(n===0?1.18:n===1?.98:.92);}
 }
 if(!update())return;const timer=setInterval(()=>{if(!update()){clearInterval(timer);mip=null}},100);
})/*CONFIG*/
