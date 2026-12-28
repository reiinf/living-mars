import concurrent.futures as cf,datetime as dt,hashlib,json,pathlib,re,subprocess,sys,time
from urllib.parse import urljoin
ROOT=pathlib.Path(__file__).parent
WORK=ROOT/'work';WORK.mkdir(exist_ok=True)
BASE='https://atmos.nmsu.edu/PDS/data/'
PRIMARY='20141129 20141218 20150111 20150210 20150310 20150410 20150510 20150604'.split()
DIAGNOSTIC='20130815 20131115 20140215 20140515 20140815 20141015'.split()
HOURS=list(range(0,24,4))
def url(day,hour):
    vol=2103+(int(day[:4])-2015)*12+int(day[4:6])-3
    return f'{BASE}MROM_{vol}/DATA/{day[:4]}/{day[:6]}/{day}/{day}{hour:02}_DDR.'
def download(url,path,expected=None):
    if path.exists() and (expected is None or path.stat().st_size==expected): return
    p=path.with_suffix(path.suffix+'.tmp')
    for i in range(3):
        u=url if not i else url+f'?retry={i}'
        r=subprocess.run(['curl','-fsSL','--connect-timeout','20','--max-time','130','--retry','0',u,'-o',str(p)],capture_output=True)
        if r.returncode==0 and p.exists() and (expected is None or p.stat().st_size==expected): p.replace(path);return
        time.sleep(1)
    raise RuntimeError(f'{url} failed, size {p.stat().st_size if p.exists() else None}, expected {expected}')
def label(s):
    assert 'MRO-M-MCS-5-DDR-V6.2' in s
    return tuple(int(re.search(x+r'\s*=\s*(\d+)',s).group(1)) for x in ('RECORD_BYTES','FILE_RECORDS')) + (int(re.search(r'\^TABLE\s*=\s*\("[^\"]+",\s*(\d+)<BYTES>',s).group(1)),)
def one(t):
    d,h=t; stem=f'{d}{h:02}_DDR.'; a=WORK/(stem+'LBL'); b=WORK/(stem+'TAB'); u=url(d,h)
    try:
        download(u+'LBL',a); row,n,off=label(a.read_text())
        download(u+'TAB',b,off-1+row*n)
        # Tabular comparisons never read or save a partial file.
        z={'id':stem[:-1],'url':u+'TAB','bytes':b.stat().st_size,'sha256':hashlib.sha256(b.read_bytes()).hexdigest(),'labelSha256':hashlib.sha256(a.read_bytes()).hexdigest(),'records':n,'recordBytes':row,'offset':off}
    except Exception as e: z={'id':stem[:-1],'url':u+'TAB','error':str(e)}
    print(z,flush=True);return z
if __name__=='__main__':
    dates=PRIMARY if len(sys.argv)<2 or sys.argv[1]=='primary' else DIAGNOSTIC if sys.argv[1]=='diagnostic' else [(dt.datetime.strptime(d,'%Y%m%d')+dt.timedelta(days=2061)).strftime('%Y%m%d') for d in PRIMARY] if sys.argv[1]=='reserve' else [(dt.datetime.strptime(d,'%Y%m%d')+dt.timedelta(days=i)).strftime('%Y%m%d') for d in PRIMARY for i in [-2,2]]
    with cf.ThreadPoolExecutor(max_workers=8) as pool:
        for z in pool.map(one,[(d,h) for d in dates for h in HOURS]):
            with open(WORK/'inventory.jsonl','a') as f: f.write(json.dumps(z)+'\n')
