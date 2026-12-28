import sys,tempfile,unittest,zipfile,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'python'))
from export import finalize
class ExportTest(unittest.TestCase):
 def test_failed_run(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d); r=p/'source';r.mkdir();(r/'results').mkdir();(r/'results'/'gap_raw.dat').write_text('test')
   f,z=finalize(r,p,{'status':'FAILED'})
   self.assertTrue((f/'dat/generated/gap_raw.dat').exists())
   for line in (f/'SHA256SUMS.txt').read_text().splitlines():
    h,n=line.split('  ',1);self.assertEqual(h,hashlib.sha256((f/n).read_bytes()).hexdigest())
   with zipfile.ZipFile(z) as a:self.assertIsNone(a.testzip())
if __name__=='__main__':unittest.main()
