import {parentPort} from 'node:worker_threads';import {dispatch} from './worker-core.mjs';
parentPort.on('message',m=>dispatch(m,(v,transfer=[])=>parentPort.postMessage(v,transfer)));
