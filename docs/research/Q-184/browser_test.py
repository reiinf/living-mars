"""Actual local Chromium, if installed; no user tabs or web changes."""
from pathlib import Path
import json,threading,functools,http.server,subprocess
from playwright.sync_api import sync_playwright
P=Path(__file__).resolve().parent
result={}
with sync_playwright() as pw:
 exe=Path(pw.chromium.executable_path);wrapper=Path('/usr/bin/chromium');attempts=[]
 for p in (exe,wrapper):
  rec={'path':str(p),'exists':p.exists()};attempts.append(rec)
  if p.exists():
   x=subprocess.run([str(p),'--version'],capture_output=True,text=True,timeout=10);rec.update(returncode=x.returncode,stdout=x.stdout.strip(),stderr=x.stderr.strip())
   if x.returncode==0:
    server=http.server.ThreadingHTTPServer(('127.0.0.1',0),functools.partial(http.server.SimpleHTTPRequestHandler,directory=str(P)));threading.Thread(target=server.serve_forever,daemon=True).start()
    try:
     with pw.chromium.launch(executable_path=str(p),headless=True,args=['--no-sandbox']) as browser:
      page=browser.new_page(viewport={'width':1280,'height':720});page.goto(f'http://127.0.0.1:{server.server_port}/browser-test.html');page.locator('#go').click();page.wait_for_function('window.result !== undefined',timeout=120000);result=page.evaluate('window.result');assert 'error' not in result,result
     result['status']='passed';break
    except Exception as e:rec['launchError']=str(e)
    finally:server.shutdown()
 else:result={'status':'unavailable','reason':'No working local Chromium; no browser timing claim'}
result['attempts']=attempts;(P/'browser-results.json').write_text(json.dumps(result,indent=2)+'\n');print(result.get('status'),flush=True)
