import datetime as dt,math,statistics as st,collections
BIN=20;N=72;SOLSEC=88775.244
PHX_DEV=[*range(50,60),*range(70,80),*range(100,110)]
PHX_HELD=[*range(60,70),*range(80,90),*range(110,120)]
JEZ_HELD=[*range(138,149),*range(290,301)];JEZ_DIAG=[345,346]
def split(site,s):return ('development' if s in PHX_DEV else 'holdout') if site=='Phoenix' else ('holdout' if s in JEZ_HELD else 'diagnostic')
def sat_ice(T):return 611.35*math.exp(22.542*(T-273.16)/(T+.32))
def sat_mk(T):return math.exp(9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T)
def utc_ls(utc,tt):
 # Mars24 algorithm Allison and McEwen 2000, J2000 TT; angles degrees.
 d=utc.timestamp()/86400+2440587.5+tt/86400-2451545
 sn=lambda x:math.sin(math.radians(x));cs=lambda x:math.cos(math.radians(x))
 m=19.3871+.52402073*d;f=270.3871+.524038496*d
 pbs=sum(a*cs(.985626*d/p+phi) for a,p,phi in ((.0071,2.2353,49.409),(.0057,2.7543,168.173),(.0039,1.1177,191.837),(.0037,15.7866,21.736),(.0021,2.1354,15.704),(.002,2.4694,95.528),(.0018,32.8493,49.095)))
 c=(10.691+3e-7*d)*sn(m)+.623*sn(2*m)+.05*sn(3*m)+.005*sn(4*m)+.0005*sn(5*m)+pbs
 z=(f+c)%360;return z,(2.861*sn(2*z)-.071*sn(4*z)+.002*sn(6*z)-c)/15

def site_ls(site,s,h=12):
 # Phoenix curated table has sol and LTST only, not UTC. Anchor to documented landing sol;
 # possible within-sol UTC offset ~1 sol, conservative uncertainty .6 degrees.
 # Jezero site label timestamps are used preferably in MEDA extraction.
 base=dt.datetime(2008,5,25,23,38,tzinfo=dt.timezone.utc) if site=='Phoenix' else dt.datetime(2021,2,18,20,55,tzinfo=dt.timezone.utc)
 return utc_ls(base+dt.timedelta(seconds=(s+(h-12)/24)*SOLSEC),65.184 if site=='Phoenix' else 69.184)
def sun_el(lat,ls,h):
 # Geometric center of the Sun with areocentric obliquity 25.19 degrees.
 p=math.radians(lat);d=math.asin(math.sin(math.radians(25.19))*math.sin(math.radians(ls)))
 return math.degrees(math.asin(math.sin(p)*math.sin(d)+math.cos(p)*math.cos(d)*math.cos(math.radians((h-12)*15))))
def phase(el):return 'night' if el < -1 else 'day' if el>1 else 'twilight'
def hhmmss(t):
 h,m,s=map(float,t.split(':'));return h+m/60+s/3600

def binindex(h):return min(71,int(h*3))
def med(values):return st.median(values) if values else None
def clean(x):return None if x is None else round(x,8) if isinstance(x,float) else x

def simple_row(site,s,b,ls=None):
 h=(b+.5)/3;z=site_ls(site,s,h)[0] if ls is None else ls;el=sun_el(68.2 if site=='Phoenix' else 18.44,z,h)
 return dict(site=site,sol=s,ls=z,lsErrorDeg=.6 if ls is None else None,ltstHour=h,elapsedSec=(s+h/24)*SOLSEC,solarElevationDeg=el,phase=phase(el),binMinutes=BIN,split=split(site,s),pH2OPa=None,pH2OErrorPa=None,vmrPpm=None,vmrErrorPpm=None,rhIcePctSensor=None,rhErrorPctSensor=None,tSensorK=None,tSensorErrorK=None,frostPointK=None,tAirK=None,tAirErrorK=None,tSurfaceK=None,tSurfaceErrorK=None,pPa=None,pErrorPa=None,windMS=None,windDirectionDeg=None,windErrorMS=None,windDirectionErrorDeg=None,sensorHeightM=None,sensorHeightRangeM=None,n={},qc={})
def statrow(vals):
 # (time,value), preserve sample support ranges, median support not interpolation
 t=[x[0] for x in vals];x=[x[1] for x in vals]
 return dict(n=len(x),firstLTST=min(t),lastLTST=max(t),medianLTST=med(t),min=min(x),max=max(x))
