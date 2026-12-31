import {dispatch} from './worker-core.mjs';self.onmessage=e=>dispatch(e.data,(v,transfer=[])=>self.postMessage(v,transfer));
