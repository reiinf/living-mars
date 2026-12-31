"""Actual Playwright Chromium launch + local benchmark; blocked is recorded.
No downloads/install; browser resources from existing local executable only.
"""
import contextlib,http.server,json,os,sys,threading,traceback
from pathlib import Path
from playwright.sync_api import sync_playwright
HERE=Path(__file__).resolve().parent
fixtures=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/q112-fixtures')
output=Path(sys.argv[2] if len(sys.argv)>2 else HERE/'browser-status.json')
files={'/old.mjs':(HERE.parent/'Q-64/model.mjs','text/javascript'),'/model.mjs':(HERE/'model.mjs','text/javascript'),'/worker.mjs':(HERE/'worker.mjs','text/javascript'),'/preview.mjs':(HERE/'preview.mjs','text/javascript'),'/valles.bin':(fixtures/'valles.bin','application/octet-stream'),'/hellas.bin':(fixtures/'hellas.bin','application/octet-stream')}
class Server(http.server.BaseHTTPRequestHandler):
    def log_message(self,*a):pass
    def do_GET(self):
        if self.path=='/':data=b'<!doctype html><meta charset=utf-8><title>Q112 Local Benchmark</title>';typ='text/html'
        elif self.path in files:fn,typ=files[self.path];data=fn.read_bytes()
        else:self.send_error(404);return
        self.send_response(200);self.send_header('Content-Type',typ);self.send_header('Content-Length',str(len(data)));self.end_headers();self.wfile.write(data)
def run():
    report={'browser_actual':'blocked','chromium_wrapper':'/usr/bin/chromium','native_binary_exists':Path('/usr/lib/chromium/chromium').exists(),'throttling_actual':False,'note':'No browser/device claim if launch blocked.'}
    with sync_playwright() as p:
        executable=p.chromium.executable_path;report['playwright_chromium_executable']=Path(executable).name;report['playwright_chromium_exists']=Path(executable).exists()
        try:
            browser=p.chromium.launch(executable_path=os.getenv('CHROMIUM_EXECUTABLE') or (executable if Path(executable).exists() else '/usr/bin/chromium'),headless=True,args=['--disable-dev-shm-usage'])
        except Exception as e:
            report['launch_error']='\n'.join(line for line in str(e).splitlines() if 'BrowserType.launch' in line or 'not found' in line or 'exitCode=' in line) or str(e).splitlines()[0];return report
        server=http.server.ThreadingHTTPServer(('127.0.0.1',0),Server);threading.Thread(target=server.serve_forever,daemon=True).start()
        try:
            page=browser.new_page(viewport={'width':390,'height':844});page.set_default_timeout(300000)
            page.goto('http://127.0.0.1:'+str(server.server_port)+'/')
            report.update(browser_actual='launched',version=browser.version,viewport={'width':390,'height':844},user_agent=page.evaluate('navigator.userAgent'))
            # No guarantee CDP main-target CPU throttling applies to dedicated
            # workers, so compare workers unthrottled only.
            runjs="""async ({site,mode})=>{
             const raw=await (await fetch('/'+site+'.bin')).arrayBuffer(),times=[];
             const sha=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
             let last=performance.now(),t=setInterval(()=>{const n=performance.now();times.push(n-last);last=n;},25);
             await new Promise(r=>setTimeout(r,30));times.length=0;last=performance.now();
             const start=performance.now();let output;
             if(mode==='worker'){
              const w=new Worker('/worker.mjs',{type:'module'});
              try{output=await new Promise((resolve,reject)=>{let r,ack;w.onmessage=({data})=>{if(data.kind==='done')r=data;else if(data.kind==='ownership')ack=data;else if(data.kind==='error')reject(Error(data.message));if(r&&ack)resolve({...r.result,final_sha256:r.result.final_sha256,ownership:ack});};w.onerror=reject;w.postMessage({kind:'solve',site,fixture:raw},[raw]);});}
              finally{w.terminate();}
             }else{
              const mod=await import(mode==='baseline'?'/old.mjs':'/model.mjs');const x=mod.unpack(raw),r=new mod.Solver(x).run(),cmp=mod.compare(r,x.reference,x.initial,x.mask);
              output={seconds:r.seconds,final_sha256:await sha(r.final.buffer),...cmp};
             }
             const end=performance.now();await new Promise(r=>setTimeout(r,35));clearInterval(t);
             return {...output,elapsed_ms:end-start,max_timer_gap_ms:Math.max(...times,0),timer_samples:times.length};
            }"""
            report['unthrottled']={site:{mode:page.evaluate(runjs,{'site':site,'mode':mode})for mode in ('baseline','candidate','worker')}for site in ('valles','hellas')}
            try:
                cdp=page.context.new_cdp_session(page);cdp.send('Emulation.setCPUThrottlingRate',{'rate':4})
                report['throttling_actual']=True;report['rate']=4;report['throttling_scope']='Main page target only; not a mobile/device verification; worker omitted.'
                report['main_target_4x']={mode:page.evaluate(runjs,{'site':'hellas','mode':mode})for mode in ('baseline','candidate')}
                cdp.send('Emulation.setCPUThrottlingRate',{'rate':1})
            except Exception as e:report['throttling_error']=str(e)
            report['browser_actual']='measured'
        except Exception as e:report['browser_test_error']=str(e)
        finally:server.shutdown();server.server_close();browser.close()
    return report
report=run();output.write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n');print(report['browser_actual'])
