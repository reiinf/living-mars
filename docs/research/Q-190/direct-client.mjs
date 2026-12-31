/** One actual direct row at a time; no arbitrary queued spectral blobs. */
export class DirectClient{
 constructor(factory){this.factory=factory;this.worker=null;this.pending=null;this.generation=0;this.next=1}
 open(){if(this.worker)throw Error('already open');const g=++this.generation,w=this.factory();this.worker=w;
  w.onmessage=e=>{const m=e.data,p=this.pending;if(g!==this.generation||!p||m.id!==p.id)return;this.pending=null;m.ok?p.resolve(m):p.reject(Error(m.error))};
  w.onerror=e=>this.abort(e.message||'worker error')
 }
 run(input,fine){if(!this.worker||this.pending)return Promise.reject(Error('not open or busy'));if(!(input instanceof ArrayBuffer)||input.byteLength<42*8||input.byteLength>(38+4*200000)*8||![0,1].includes(fine))return Promise.reject(Error('bounded packet'));
  const id=this.next++;return new Promise((resolve,reject)=>{this.pending={id,resolve,reject};try{this.worker.postMessage({id,input,fine},[input])}catch(e){this.pending=null;reject(e)}})}
 abort(reason='aborted'){this.generation++;const w=this.worker,p=this.pending;this.pending=null;this.worker=null;w?.terminate();p?.reject(Error(reason))}
 close(){this.abort('closed')}
}
