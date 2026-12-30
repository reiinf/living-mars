// Test the actual browser worker module in a Node worker, not a browser.
import {parentPort,workerData} from 'node:worker_threads';
const nativeFetch=globalThis.fetch;
globalThis.fetch=(url,opts)=>nativeFetch(new URL(url,workerData.base),opts);
globalThis.self={postMessage:msg=>parentPort.postMessage(msg)};
await import('./worker.mjs');
parentPort.on('message',data=>globalThis.self.onmessage({data}));
