"""Checks for the offline cap/volume comparisons, without a mesh generator."""
import unittest

import numpy as np

from compare_dual import FV_V1, _projected_moments, moments


def stacked_prisms():
    # Non-rectangular section: area centroid differs from vertex mean.
    points = np.array([(x, y, z) for z in (0, 1, 3)
                       for x, y in ((0, 0), (2, 0), (1, 1), (0, 1))], dtype=float)
    loops = [[4, 5, 6, 7], [3, 2, 1, 0], [8, 9, 10, 11]]
    for base in (0, 4):
        for i in range(4):
            a, b = base+i, base+(i+1) % 4
            loops.append([a, b, b+4, a+4])
    owner = np.array([0, 0, 1]+[0]*4+[1]*4)
    return points, owner, np.array([1]), np.full(len(loops), 4), np.ravel(loops)


class CapMetrics(unittest.TestCase):
    def test_chunking_and_directed_shared_face(self):
        p, *rest = stacked_prisms()
        offset = np.array([5432., -112., 987.])
        expected = np.array([7/9, 4/9, 1.])
        for chunk in (1, 3, 65536):
            fc, area, vol, cc = _projected_moments(p+offset, *rest, 2, chunk)
            np.testing.assert_allclose(fc[0]-offset, expected, rtol=0, atol=1e-11)
            np.testing.assert_allclose(area[0], [0, 0, 1.5])
            np.testing.assert_allclose(vol, [1.5, 3.])
            np.testing.assert_allclose(cc-offset, [[7/9, 4/9, .5], [7/9, 4/9, 2.]])
            left = (fc[0]-cc[0]) @ area[0]
            right = (cc[1]-fc[0]) @ area[0]
            self.assertGreater(left, 0)
            self.assertAlmostEqual(right/left, 2.)

    def test_warped_shared_face(self):
        p, *rest = stacked_prisms()
        p[6, 2] = 1.5
        fc, area, vol, _ = _projected_moments(p, *rest, 2)
        # Exact projected fractions for the four triangles of the face fan:
        # 52/164, 45/164, 30/164 and 37/164 (not equal or unsigned areas).
        np.testing.assert_allclose(area[0], [-.25, -.5, 1.5])
        np.testing.assert_allclose(fc[0], [98/123, 56/123, 275/246])
        self.assertAlmostEqual(vol.sum(), 4.5)

    def test_declared_volume_and_convention_must_match(self):
        q = dict(topology={'cells': 2}, metrics={'total_volume': 4.5})
        mesh = stacked_prisms()
        for declaration in ({}, {'fv_convention': FV_V1}):
            np.testing.assert_allclose(moments('case', {**q, **declaration}, *mesh)[2], [1.5, 3.])
        for unknown in (None, 'other-method'):
            with self.assertRaisesRegex(ValueError, 'unsupported FV convention'):
                moments('case', dict(q, fv_convention=unknown), *mesh)
        with self.assertRaisesRegex(ValueError, 'signed volume mismatch'):
            moments('case', dict(q, fv_convention=FV_V1, metrics={'total_volume': 4.6}), *mesh)

    def test_invalid_face_and_inverted_cell_are_not_ratios(self):
        p, o, n, size, nodes = stacked_prisms()
        with self.assertRaisesRegex(ValueError, 'nonpositive signed'):
            _projected_moments(p, o, n, size, nodes.reshape(-1, 4)[:, ::-1].ravel(), 2)
        nodes[:4] = nodes[0]
        with self.assertRaisesRegex(ValueError, 'face area'):
            _projected_moments(p, o, n, size, nodes, 2)


if __name__ == '__main__':
    unittest.main()
