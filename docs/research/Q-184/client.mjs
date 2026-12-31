// One inflight message, strict generation, explicit abort/restart; no queue.
export class Client{
 constructor(factory){this.factory=factory;this.gen=0;this.next=1;this.current=null;this.worker=null}
 async open(manifest,derived){if(this.worker)throw Error('already open');const g=++this.gen,w=this.factory();this.worker=w;w.onmessage=e=>this.receive(g,e.data);w.onerror=e=>this.abort(e.message||'worker error');const b=derived.slice(0);return this.call({kind:'init',id:this.next++,manifest,derived:b},[b])}
 receive(g,msg){if(g!==this.gen||!this.current||msg.id!==this.current.id)return;const x=this.current;this.current=null;if(msg.ok)x.resolve(msg);else x.reject(Error(msg.error))}
 call(m,transfer=[]){if(!this.worker||this.current)return Promise.reject(Error('not open or busy'));return new Promise((resolve,reject)=>{this.current={id:m.id,resolve,reject};try{this.worker.postMessage(m,transfer)}catch(e){this.current=null;reject(e)}})}
 async select(input,columns,method,mode,wantFinish=false){const id=this.next++;return this.call({kind:'select',id,input,columns,method,mode,wantFinish},[input])}
 async finish(id,index,moments){return this.call({kind:'finish',id,index,moments},[index,moments])}
 async discard(id){return this.call({kind:'discard',id})}
 abort(reason='aborted'){this.gen++;const w=this.worker;this.worker=null;w?.terminate();const x=this.current;this.current=null;x?.reject(Error(reason))}
 close(){this.abort('closed')}
}
