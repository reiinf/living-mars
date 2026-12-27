#!/usr/bin/env python3
"""Obtain time/season coordinates from PDS observation labels. No temperature or radiation targets."""
import argparse,sys,json,concurrent.futures,urllib.request,xml.etree.ElementTree as ET,hashlib,time
from pathlib import Path
HERE=Path(__file__).resolve().parent
from extract import old,Q7

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--cache',type=Path,required=True);a=ap.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
 def one(s):
  url=old.url_for(s,'DER_TIRS',4 if s<100 else 3)+'.xml';data=old.get(a.cache,url,True);root=ET.fromstring(data);return (s,[float(root.findtext('.//{*}start_solar_longitude')),float(root.findtext('.//{*}stop_solar_longitude'))])
 # One bracketing day each side; date indices for main study are never changed.
 with concurrent.futures.ThreadPoolExecutor(4) as ex: labels=dict(ex.map(one,[*range(29,37),*range(137,147)]))
 (HERE/'seasons.json').write_text(json.dumps(labels,indent=2)+'\n')
if __name__=='__main__':main()
