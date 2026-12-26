// Local, lazily started decoder: no external access or world state.
self.onmessage=async e=>{
 const {id,url,size}=e.data??{};
 if(typeof OffscreenCanvas!=='function'||typeof createImageBitmap!=='function'){self.postMessage({id,unsupported:true});return;}
 let bitmap,canvas;
 try{
  if(!Number.isInteger(id)||!Number.isInteger(size)||size!==1536)throw Error('Размер плитки');
  const target=new URL(url);if(target.origin!==self.location.origin)throw Error('Сторонний источник не разрешён');
  const response=await fetch(target.href);if(!response.ok)throw Error('Плитка '+response.status);
  bitmap=await createImageBitmap(await response.blob());
  if(bitmap.width!==size||bitmap.height!==size)throw Error('Размер плитки');
  canvas=new OffscreenCanvas(size,size);const ctx=canvas.getContext('2d',{willReadFrequently:true});
  if(!ctx){self.postMessage({id,unsupported:true});return;}
  ctx.drawImage(bitmap,0,0);const rgba=ctx.getImageData(0,0,size,size).data,gray=new Uint8Array(size*size);
  for(let i=0;i<gray.length;i++)gray[i]=rgba[4*i];
  self.postMessage({id,ok:true,buffer:gray.buffer},[gray.buffer]);
 }catch{self.postMessage({id,ok:false});}
 finally{bitmap?.close();if(canvas)canvas.width=canvas.height=1;}
};
