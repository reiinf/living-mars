#!/usr/bin/env python3
"""Fast mathematics/quality checks independent of 162MB public data."""
import unittest,math
from reduce import integrate,actual,RGAS,G
class ProfileTests(unittest.TestCase):
    def make(self,start=610.,n=60,k=.0001,T=210.):
        return [{'1':0,'PRES':start*math.exp(-.125*i),'T':T,'T_ERR':0.,'DUST':k*(start*math.exp(-.125*i))*1000*G/(RGAS*T),'DUST_ERR':0.,'ALT':max(0,(math.log(610/start)+i*.125)*RGAS*T/(1000*G))}for i in range(n)]
    def test_uniform_mixing(self):
        z=self.make();r=integrate(610,z);top=z[-1]['PRES']*math.exp(-.0625)
        self.assertAlmostEqual(r['total'],.0001*(610-top),places=11)
        self.assertAlmostEqual(sum(r['weights']),1.,places=12)
        self.assertAlmostEqual(sum(r['weights'][:6]),305/(610-top),places=11)
        self.assertEqual(r['missingFraction'],0.)
    def test_truncated_split(self):
        z=self.make(start=244,n=60);a=integrate(610,z,extension=0);b=integrate(610,z,extension=1);c=integrate(610,z,extension=2)
        self.assertEqual(sum(a['weights'][:6]),0.)
        top=z[-1]['PRES']*math.exp(-.0625)
        self.assertAlmostEqual(sum(b['weights'][:6]),305/(610-top),places=11)
        self.assertLess(b['bottomPressureFraction'],.5)
        self.assertGreater(b['missingFraction'],.5)
        self.assertGreater(sum(c['weights'][:6]),sum(b['weights'][:6]))
        for r in (a,b,c):self.assertAlmostEqual(sum(r['weights']),1.,places=12)
    def test_actual_quality(self):
        z=self.make(start=560.,n=60);r=integrate(610,z)
        h={'DUST_QUAL':1,'P_QUAL':0,'P_SURF':610.,'P_SURF_ERR':30.,'DUST_COLUMN':r['total'],'DUST_COLUMN_ERR':.001,'GQUAL':0}
        a,e=actual(h,z);self.assertIsNone(e);self.assertTrue(a['strict'])
        h['GQUAL']=6;a,e=actual(h,z);self.assertIsNone(e);self.assertFalse(a['conditional']);self.assertFalse(a['strict'])
        h['GQUAL']=0;h['DUST_COLUMN']*=2;a,e=actual(h,z);self.assertIsNone(a);self.assertEqual(e,'columnMismatch')
    def test_internal_gap_no_fill(self):
        z=self.make();z[6]['DUST']=-9999
        h={'DUST_QUAL':1,'P_QUAL':0,'P_SURF':610.,'P_SURF_ERR':30.,'DUST_COLUMN':.06,'DUST_COLUMN_ERR':.001,'GQUAL':0}
        a,e=actual(h,z);self.assertIsNone(a);self.assertEqual(e,'internalMissingLevels')
if __name__=='__main__':unittest.main()
