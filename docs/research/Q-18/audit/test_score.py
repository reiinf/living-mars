#!/usr/bin/env python3
import unittest
from score import bt, groupmatch, score, b_metrics, metrics

class Test(unittest.TestCase):
    def test_operator(self):
        for source in ['TES','MCS']:
            self.assertAlmostEqual(bt(200,1.,source),200)
            self.assertLess(bt(200,.95,source),200)
        self.assertAlmostEqual(bt(270,.95,'MCS'),263.43447736440515,places=7)
    def test_invalid_emissivity(self):
        with self.assertRaises(ValueError):bt(200,1.02,'MCS')
    def test_no_fill(self):
        rows=[{'id':'one'},{'id':'two'}]
        got,missing=groupmatch(rows,['a','b'],lambda i,c:None if i=='one' and c=='b' else 200.)
        self.assertEqual(len(got),1);self.assertEqual(missing,['one'])
    def test_duplicate(self):
        with self.assertRaises(AssertionError):groupmatch([{'id':'a'},{'id':'a'}],['c'],lambda i,c:200.)
    def test_equal_block(self):
        r={'sensor':'TES','my':26,'LsMean':248,'LtMean':2,'lat0':-60}
        x=[(r,2)]*10+[({**r,'LsMean':312},4)]
        self.assertEqual(b_metrics(x,30)['nBlocks'],2);self.assertAlmostEqual(b_metrics(x,30)['biasK'],3)
        self.assertAlmostEqual(b_metrics(x,30)['rmseK'],10**.5)
    def test_score_holdout_separate(self):
        rows=[{'id':i,'sensor':s,'my':26 if s=='TES' else 32,'LsMean':ls,'LtMean':h,'lat0':-60,'TbK':200,'primary':(ls>=240)} for i,(s,ls,h) in enumerate((('TES',245,2),('TES',315,14),('MCS',245,2),('MCS',330,14),('MCS',90,14)))]
        p=lambda i,c:200 if (i<2 and c=='a') or (i>=2 and c=='b') else 205
        out=score(rows,['a','b'],p,['a'])['parts']
        self.assertEqual(out['TES26-warm']['rankingAtUnitEmissivity'][0],'a');self.assertEqual(out['MCS32-warm']['rankingAtUnitEmissivity'][0],'b');self.assertEqual(out['MCS32-warm']['nMatched'],2);self.assertEqual(out['MCS32-all-qc']['nMatched'],3)
if __name__=='__main__':unittest.main()
