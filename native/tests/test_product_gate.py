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
        self.facts={'pass':True,'status':'ok','product_status':'ok','native_status':'ok','fv_skew':fv,
            'fv_convention':'projected-area/signed-pyramids/mean-of-face-centres/v1',
            'fv_stencil':dict(direction_tolerance=1e-10,deficient=0,interior_cells=1,sample=[]),
            'topology':dict(cells=3),'metrics':dict(low_weight_faces=0,negative_volumes=0,min_face_weight=.1,min_cell_volume=1),
            'criteria':dict(min_face_weight=.05,skewness_fail=4,min_volume_ratio=.01,non_orthogonal_warn=65,non_orthogonal_fail=90)}
        self.sign()
    def sign(self):
        report=self.root/'quality_checks.json';report.write_text(json.dumps(self.facts))
        (self.root/'assembled-outlet.quality.sha256').write_text(sha(report))
    def test_status_and_rank_are_independent(self):
        self.facts['product_status']='failed';self.sign();self.assertFalse(self.ok())
        self.facts['product_status']='ok';self.facts['fv_stencil']['deficient']=1;self.sign();self.assertFalse(self.ok())
        del self.facts['fv_stencil'];self.sign();self.assertRaises(KeyError,self.ok)
    def test_untrusted_limits(self):
        self.facts['criteria']['min_face_weight']=.01;self.sign();self.assertFalse(self.ok())
    def test_missing_or_changed_sidecar(self):
        p=self.folder/'meshflowLayers';p.write_text('v3');self.assertRaises(ValueError,self.ok)
        with (self.root/'assembled-outlet.sha256').open('a') as f:f.write(f'{sha(p)}  {p.name}\n')
        self.assertTrue(self.ok());p.write_text('v2');self.assertRaises(ValueError,self.ok)
    def test_stale_product(self):
        self.facts['product_status']='failed'
        (self.root/'quality_checks.json').write_text(json.dumps(self.facts));self.assertRaises(ValueError,self.ok)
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
