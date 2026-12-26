"""Quality contract: evidence is not interchangeable between jobs or checks."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from strict_readback import mesh_signatures, same_layers, sha, verified_external


class Contract(unittest.TestCase):
    def test_layer_roundoff_is_not_a_missing_column(self):
        a = {'base': {'depth': 4, 'ratio': [7.858480479756855]}}
        self.assertTrue(same_layers(a, {'base': {'depth': 4, 'ratio': [7.858480479756854]}}))
        self.assertFalse(same_layers(a, {'base': {'depth': 3, 'ratio': [7.858480479756855]}}))
        self.assertFalse(same_layers(a, {'base': {'depth': 4, 'ratio': [7.8584]}}))
        self.assertFalse(same_layers(a, {'other': a['base']}))
        self.assertFalse(same_layers(a, None))

    def test_of14_requires_log_and_identity(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            poly = root/'mesh/constant/polyMesh'
            poly.mkdir(parents=True)
            for name in ['owner', 'neighbour', 'points', 'faces', 'boundary', 'meshflowLayers']:
                (poly/name).write_text(name)
            log = root/'model-prism.log'
            Path(str(log)+'.mesh.sha256').write_text(''.join(
                f'{signature}  {name}\n' for name,signature in mesh_signatures(poly).items()))
            def emit(text):
                log.write_text('Version: 14\nExec   : checkMesh -case test -nonOrthThreshold 65\n'+text)
                Path(str(log)+'.sha256').write_text(sha(log))
            def check():
                return verified_external(root,root,'model/prism',dict(exit='0',verdict='ok'))
            emit('Mesh OK.\nEnd\n')
            self.assertTrue(check())
            emit('Mesh OK.\nFailed 1 mesh checks.\nEnd\n')
            self.assertFalse(check())
            emit('Mesh OK.\n')
            self.assertFalse(check())
            emit('Mesh OK.\nEnd\n')
            (poly/'meshflowLayers').write_text('wrong layer table')
            self.assertFalse(check())


if __name__=='__main__':
    unittest.main()
