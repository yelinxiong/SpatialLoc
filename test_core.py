import numpy as np
import pandas as pd
import spatialloc as tool
import unittest

class TestCore(unittest.TestCase):

    def test_ratio(self):
        from example import demo
        a = demo().iloc[0]
        self.assertEqual((a.cell_id,a.edge_px,a.interior_px,a.ratio,a.edge_coverage),(42,16,8,2,1))

    def test_contact(self):
        labels = np.tile([1,1,1,3,3,3],(3,1))
        self.assertTrue(tool.edge_masks(labels,labels*0)[0][1,2:4].all())

    def test_zero_and_missing(self):
        a = np.ones((3,3),int)
        x = np.zeros_like(a,float)
        self.assertTrue(np.isnan(tool.quantify(a,a*0,x,1).ratio[0]))
        x[0,0] = np.nan
        self.assertTrue(np.isnan(tool.quantify(a,a*0,x,1).edge_coverage[0]))

    def test_mismatch(self):
        with self.assertRaises(ValueError):
            tool.edge_masks(np.zeros((2,2)),np.zeros((2,3)))

    def test_invalid_nonedge_sum(self):
        _, _, ratio, reason = tool.nonedge_metrics(2, 9, 9, 3, 8, 9)
        self.assertTrue(np.isnan(ratio))
        self.assertEqual(reason.item(), 'invalid_source_pixels')
