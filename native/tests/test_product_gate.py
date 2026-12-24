"""Negative control: do not convert a zero-exit Failed, stale log or a bad boundary to success."""
import sys,json,unittest,hashlib,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'examples/fan8025'))
from product_gate import check,collect,sha

class Gate(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        self.root=p=Path(tmp.name);self.folder=f=p/'constant/polyMesh';f.mkdir(parents=True)
        for k in ['points','faces','owner','neighbour','boundary']:(f/k).write_text(k)
        (p/'assembled-outlet.sha256').write_text(''.join(f'{sha(g)}  {g.name}\n' for g in f.iterdir()))
        self.receipts=[]
        for limit in (65,80):
            self.receipts.append(dict(profile='assembled',zone='outlet',degrees=str(limit),exit='0',verdict='ok'))
            self.record(limit)
        self.skew(0)
    def record(self,lim,tail='Mesh OK.\nEnd\n',version='14',threshold=None):
        file=self.root/f'assembled-outlet-{lim}.log'
        file.write_text(f'Version: {version}\nExec   : checkMesh -constant -nonOrthThreshold {threshold or lim}\n'+tail)
        (self.root/(file.name+'.sha256')).write_text(sha(file))
    def skew(self,n):
        part=dict(invalid=0,maximum=1,over_limit=0)
        fv=dict(threshold=4,external_verdict='not_evaluated',internal=part,boundary=dict(part,over_limit=n))
        fv['pass']=not n
        (self.root/'quality_checks.json').write_text(json.dumps({'pass':True,'status':'ok','fv_skew':fv}))
    def ok(self):return check(self.root,self.root,'assembled','outlet',self.receipts)['pass_all']
    def test_positive_and_real_failure_wording(self):
        self.assertTrue(self.ok());self.record(65,'Failed 1 mesh checks.\nEnd\n');self.assertFalse(self.ok())
        self.record(65,'Mesh OK.\nFailed 1 mesh checks.\nEnd\n');self.assertFalse(self.ok())
        self.record(65,'Mesh OK.\n');self.assertFalse(self.ok())
    def test_bad_boundary(self):self.skew(1);self.assertFalse(self.ok())
    def test_stale_geometry(self):
        (self.folder/'points').write_text('different');self.assertRaises(ValueError,self.ok)
    def test_stale_or_wrong_log(self):
        (self.root/'assembled-outlet-65.log').write_text('other');self.assertRaises(ValueError,self.ok)
        self.record(65,version='13');self.assertRaises(ValueError,self.ok)
        self.record(65,threshold=80);self.assertRaises(ValueError,self.ok)
    def test_missing_bundle(self):self.assertFalse(collect(self.root,self.root)['verified'])
    def test_reused_or_failed_receipt(self):
        self.receipts[0]['exit']='1';self.assertFalse(self.ok())
        self.receipts.append(self.receipts[1]);self.assertRaises(ValueError,self.ok)

if __name__=='__main__':unittest.main()
