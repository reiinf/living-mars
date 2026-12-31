/** Minimal Node worker_threads bridge; worker module otherwise unchanged. */
import {parentPort} from 'node:worker_threads';
globalThis.self={postMessage:(x,transfer=[])=>parentPort.postMessage(x,transfer)};
await import('./worker.mjs');
parentPort.on('message',data=>self.onmessage({data}));
