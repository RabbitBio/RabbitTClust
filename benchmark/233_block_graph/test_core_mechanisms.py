"""Independent arithmetic tests for the offline representative recheck."""
import unittest
from representative_refinement_diagnostic import compose


class ComposeTests(unittest.TestCase):
    def test_directions_and_unencoded_columns(self):
        for old_sign in [-1,1]:
            for new_sign in [-1,1]:
                old_offset=109 if old_sign==-1 else 100
                # Original positions 100..109 map to old representative 0..9.
                original={'query':{'0':[[0,10,old_sign,old_offset]]}}
                # Old positions 0..2 and 5..9 are aligned, 3..4 are insertions.
                refined={'p0':{'7':[[20,23,1,-20],[25,30,1,-20]]}}
                if new_sign==-1:
                    refined={'p0':{'7':[[20,25,-1,29],[27,30,-1,29]]}}
                actual=compose(original,refined,{'0':10})['query']
                seen={}
                for label,runs in actual.items():
                    for lo,hi,sign,offset in runs:
                        for p in range(lo,hi):
                            q=sign*p+offset
                            self.assertNotIn(q,seen)
                            seen[q]=(label,p)
                self.assertEqual(set(seen),set(range(100,110)))
                for old in range(10):
                    q=old_sign*old+old_offset
                    expected=('old:0',old) if old in [3,4] else ('new:7',old+20 if new_sign==1 else 29-old)
                    self.assertEqual(seen[q],expected)


if __name__=='__main__':unittest.main()
