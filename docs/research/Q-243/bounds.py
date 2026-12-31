"""Finite-energy equilibrium screens. Not a route or an elapsed-time claim."""
from model import *
import json, hashlib

def main():
 p=P/'results.json';data=json.loads(p.read_text());out=[];checks=0
 for z in data['runs']:
  A,B,ice=z['endA'],z['endB'],z['finalFrost'];d=A['d']+B['d'];w=A['w']+B['w']+ice;C=A['C']+B['C'];V=A['V']+B['V']+ice/RI;U=A['U']+B['U']
  # Full mixing only within these escrow banks, no infinite atmosphere,
  # no new thermal boundary, no work. Same final energy. Geometry and
  # timescale of actually reaching this state remain unknown.
  eq=m.q225.rigid(d,w,C,V,U);melt=q.melt(d,w,V,0.);onset=melt['U']+C*melt['T'];onsetState=m.q225.fixed(melt['T'],d,melt['v'],melt['i'],melt['l'],C,melt['P']);wallEq=m.phase(m.Bank(B['d'],B['w']+ice,B['U'],B['V']+ice/RI,B['C']));release=ice-min(ice,wallEq['i'])
  # Total inventory + compact geometry is a strict arbitrary-transient
  # bound for this sleeve. Energy screen is supplemental: existence of
  # condensed ice even in equilibrium cannot identify its position.
  upper=min(w,z['capacity']);assert ice<=upper+1e-16;checks+=1
  for actual,target,tol in [(eq['U'],U,3e-5),(eq['w'],w,1e-12),(eq['V'],V,2e-12),(eq['d'],d,1e-14),(wallEq['U'],B['U'],3e-5),(wallEq['w'],B['w']+ice,1e-12),(wallEq['V'],B['V']+ice/RI,2e-12)]:assert abs(actual-target)<=tol;checks+=1
  assert eq['S']>=A['S']+B['S']-1e-8 and wallEq['S']>=B['S']-1e-8;checks+=2
  if U<onset-1e-6:assert eq['l']==0;checks+=1
  out.append(dict(name=z['name'],strictSleeveMassUpper=upper,globalStock=dict(dry=d,water=w,V=V,C=C,U=U),fullyMixedFiniteEquilibrium=eq,energyToFirstGlobalMelt=onset-U,firstGlobalMeltState=onsetState,wallFullContactEquilibrium=wallEq,frostMustReleaseForFullWallContact=release,wallContactEntropyGain=wallEq['S']-B['S'],noTimeOrGeometryClaim=True))
 (P/'bounds.json').write_text(json.dumps(dict(sourceSHA=hashlib.sha256(p.read_bytes()).hexdigest(),checks=checks,cases=out),indent=2,allow_nan=False)+'\n');print('finite equilibrium bounds checks',checks)
if __name__=='__main__':main()
