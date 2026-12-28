#!/usr/bin/env python3
"""Frozen Q19 score. No assimilation, no fitted parameters, no pooling proxy/nadir-like support."""
import json,gzip,math,hashlib,argparse
from pathlib import Path
from collections import defaultdict
import numpy as np
HERE=Path(__file__).parent
read=lambda p:json.loads(gzip.decompress(p.read_bytes()))
sha=lambda x:hashlib.sha256(x).hexdigest()
def mean(x):return float(np.mean(x)) if len(x) else None
def rms(x):return float(np.sqrt(np.mean(np.square(x)))) if len(x) else None
def score_case(rows,p,ppmv,idx):
 if not idx:return {'N':0,'sols':0}
 obs=np.array([rows[i]['observedP'] for i in idx],float);pred=np.array([p[i] for i in idx],float)
 delta=pred-obs; groups=defaultdict(list);lg=[]
 for j,i in enumerate(idx):
  r=rows[i];groups[(r['site'],r['sol'])].append(j)
  lg.append(math.log(pred[j]/obs[j]) if pred[j]>0 else None)
 bySol={};lb=[];ma=[];errors=[];validVMR=[];author=[]
 for k,j in sorted(groups.items()):
  x=delta[j];log=[lg[m] for m in j if lg[m] is not None];a={'N':len(j),'rmsePa':rms(x),'maePa':mean(abs(x)),'biasPa':mean(x),'logRMSE':rms(log),'invalidLogN':len(j)-len(log)}
  bySol[str(k)]=a;ma.append(a['maePa'])
  if a['logRMSE'] is not None and a['invalidLogN']==0:lb.append(a['logRMSE'])
 for j,i in enumerate(idx):
  rr=rows[i];u=rr.get('pError')
  if u is not None and u>=0:errors.append(abs(delta[j])<=u)
  o=rr.get('observedVMR');pp=ppmv[i]
  if o is not None and pp is not None:validVMR.append(pp-o)
  au=rr.get('authorVMR');err=rr.get('authorVMRError')
  if au is not None and err is not None and pp is not None:author.append((pp-au,abs(pp-au)<=err))
 return {'N':len(idx),'sols':len(groups),'rmsePa':rms(delta),'maePa':mean(abs(delta)),'biasPa':mean(delta),'equalSolMAEPa':mean(ma),'equalSolRMSEPa':mean([q['rmsePa']for q in bySol.values()]),'equalSolLogRMSE':mean(lb) if len(lb)==len(groups) else None,'invalidLogN':sum(x is None for x in lg),'VMR_N':len(validVMR),'VMR_RMSEPpm':rms(validVMR),'pUncertainty_N':len(errors),'withinReportedPErrorFraction':mean(errors),'authorVMR_N':len(author),'authorVMR_RMSE_Ppm_diagnostic':rms([x for x,_ in author]),'authorWithinReportedErrorFraction_diagnostic':mean([x for _,x in author]),'bySol':bySol}
def role(r):
 if r['site']=='Phoenix':return 'Phoenix-'+r['split']+'-'+(r['type'] or 'no-forcing')
 season='dry' if 138<=r['sol']<=148 else 'wet' if 290<=r['sol']<=300 else 'other'
 return 'Jezero-'+season+'-'+r['split']+'-'+(r['type'] or 'no-forcing')
def ps_ice(T):
 if T is None or not 110<=T<=273.16:return None
 return math.exp(9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T)
def robust_sub(r):
 t=r.get('tSkin');te=r.get('tSkinError');p=r.get('observedP');pe=r.get('pError')
 if r.get('type')!='measured-skin' or None in (t,te,p,pe):return False
 sat=ps_ice(t-te)
 return sat is not None and p+pe<sat
def window_metrics(rows,p,idx):
 g=defaultdict(list)
 for i in idx:g[(rows[i]['site'],rows[i]['sol'])].append(i)
 out={}
 for name,a,b,c,d in [('evening',18,21,21,24),('dawn',0,6,6,9)]:
  zz=[]
  for key,ii in g.items():
   left=[i for i in ii if a<=rows[i]['lt']<b];right=[i for i in ii if c<=rows[i]['lt']<d]
   if len(left)<2 or len(right)<2:continue
   obs=mean([rows[i]['observedP']for i in right])-mean([rows[i]['observedP']for i in left]);pred=mean([p[i]for i in right])-mean([p[i]for i in left]);
   # Only actual measured surface, not air-as-skin.
   rh=[rows[i].get('obsRHiceGround')for i in left+right]
   sub=all(x is not None and x<100 for x in rh)
   obsDir=int(obs>0)-int(obs<0);predDir=int(pred>0)-int(pred<0)
   zz.append(dict(site=key[0],sol=key[1],N=[len(left),len(right)],dObservedPa=obs,dModelPa=pred,actualGroundSubsat=sub,robustSubsatKnownErrors=all(robust_sub(rows[i])for i in left+right),directionAgrees=obsDir==predDir))
  out[name]={'pairedSolN':len(zz),'directionFraction':mean([x['directionAgrees']for x in zz]),'deltaMAEPa':mean([abs(x['dModelPa']-x['dObservedPa'])for x in zz]),'actualGroundSubsatN':sum(x['actualGroundSubsat']for x in zz),'robustSubsatKnownErrorsN':sum(x['robustSubsatKnownErrors']for x in zz),'rows':zz}
 return out
def analyze(work,out):
 rr=read(work/'predictions.json.gz');s=read(work/'case-summaries.json.gz');rows=rr['rows'];cc=rr['cases']
 assert sha(gzip.decompress((work/'predictions.json.gz').read_bytes()))==s['rawPredictionSHA']
 groups=defaultdict(list)
 for i,r in enumerate(rows):groups[role(r)].append(i)
 families=defaultdict(list)
 for name,c in s['cases'].items():families[c['cfg']['family']].append(name)
 core=[f'{m}_H100_d10_{k}' for m in ['J97','ZQ97'] for k in ['fixed','transport','frost','sorption','combined'] if f'{m}_H100_d10_{k}' in cc]
 levels={'allPredicted':1,'completeConditional':2,'strictComplete':3}
 stats={};support={};allCases={};commonScores={}
 modes=lambda n:s['cases'][n]['cfg']['mode']
 boundFails={n:{q['segment']for q in c['segments'] if 'ledger'in q and q['ledger']['domain']['columnExceed']>0} for n,c in s['cases'].items()}
 def eligible(n,i,flag):
  c=cc[n]
  return c['p'][i] is not None and c['marks'][i]>=flag and (flag==1 or c['segment'][i] not in boundFails[n])

 for k,ii in sorted(groups.items()):
  stats[k]={};support[k]={'nHumidity':len(ii),'sols':len({rows[i]['sol']for i in ii})};allCases[k]={};commonScores[k]={}
  for label,flag in levels.items():
   central=[i for i in ii if core and all(eligible(n,i,flag)for n in core)]
   stats[k][label]={'commonN':len(central),'commonSols':len({rows[i]['sol']for i in central}),'byCase':{}}
   for n in core:
    x=score_case(rows,cc[n]['p'],cc[n]['vmr'],central);x['windows']=window_metrics(rows,cc[n]['p'],central)
    if k.startswith('Phoenix'):
     for sk,subset in [('excludeSol60',[i for i in central if rows[i]['sol']!=60]),('metOverlapOrGapLE5',[i for i in central if rows[i].get('timeGapMin')is not None and rows[i]['timeGapMin']<=5])]:
      x[sk]=score_case(rows,cc[n]['p'],cc[n]['vmr'],subset)
    stats[k][label]['byCase'][n]=x
   # To compare different assumptions, ONLY same central support with full coverage; leave incomplete separate.
   commonScores[k][label]={}
   for n,c in cc.items():
    jj=[i for i in central if eligible(n,i,flag)]
    if len(jj)!=len(central) or not jj:commonScores[k][label][n]={'N':len(jj),'commonN':len(central),'completeCommonSupport':False};continue
    q=score_case(rows,c['p'],c['vmr'],jj);q.pop('bySol');q['completeCommonSupport']=True;commonScores[k][label][n]=q
   # Each family direct comparison has identical geometry/opening. All retained, not ranked.
   allCases[k][label]={}
   for fam,names in families.items():
    common=[i for i in ii if all(eligible(n,i,flag)for n in names)]
    if not common:continue
    z={};
    for n in names:
     q=score_case(rows,cc[n]['p'],cc[n]['vmr'],common);q.pop('bySol');z[modes(n)]=q
    allCases[k][label][fam]={'N':len(common),'sols':len({rows[i]['sol']for i in common}),'modes':z}
 results={'method':'All parameter hypotheses retained. Equal-sol errors on common central support; family-internal comparisons separately. No rank across partial support. Strict complete = same-time true met+skin 95%, >=6 observed humidities, no re-opening after first hour, reject complete score if imposed dry equivalent column bound violated; conditional/proxy and partial diagnostic only. pH2O Pa, logarithmic residuals no invented zero floor. Windows local clock, not actual polar day/night. Source uncertainty only when present. Training/holdout groups never reassigned.','caseCount':len(cc),'nRows':len(rows),'sourceSHA':s['sourceSHA'],'support':support,'core':stats,'commonAlternativeScores':commonScores,'matchedFamilyComparisons':allCases}
 out.mkdir(parents=True,exist_ok=True);data=(json.dumps(results,separators=(',',':'),allow_nan=False)+'\n').encode();(out/'scores.json.gz').write_bytes(gzip.compress(data,mtime=0));
 brief={'rawScoresSHA':sha(data),'nCases':len(cc),'nRows':len(rows),'sourceSHA':s['sourceSHA'],'roles':{}}
 for roleName,z in stats.items():
  zz={}
  for l,a in z.items():
   val={}
   for n,q in a['byCase'].items():val[n]={k:v for k,v in q.items()if k in ('N','sols','equalSolMAEPa','equalSolRMSEPa','equalSolLogRMSE','invalidLogN','VMR_RMSEPpm','withinReportedPErrorFraction')}
   # Report full alternative range and count; do not choose a favorite.
   alt=[q['equalSolMAEPa'] for n,q in commonScores[roleName][l].items()if q.get('completeCommonSupport') and 'equalSolMAEPa'in q]
   zz[l]={'commonN':a['commonN'],'commonSols':a['commonSols'],'centralModes':val,'alternativesWithCommonSupport':len(alt),'allCommonMAERangePa':[min(alt),max(alt)]if alt else None}
  brief['roles'][roleName]=zz
 (out/'score-summary.json').write_text(json.dumps(brief,indent=2,allow_nan=False)+'\n')
 print([(k,[(a,v['commonN'],v['commonSols'])for a,v in z.items()])for k,z in brief['roles'].items()])
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--work',type=Path,default=HERE/'work');p.add_argument('--out',type=Path,default=HERE);a=p.parse_args();analyze(a.work,a.out)
