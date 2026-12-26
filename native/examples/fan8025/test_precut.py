"""Run with Python -B, NumPy and Shapely. No CAD kernel or solver needed."""

import unittest
import numpy as np
import shapely as sh
from assemble import Cuts
from precut import InvalidPortSupport, _geometry, _quality, _restore_port_vertices, coalesce


class TestPort(unittest.TestCase):
    def test_signed_weight_and_bad_incident_cells(self):
        # Two prepared centres: a near-zero FV support can be hidden by the
        # arithmetic vertex mean. The failed trial must name both cells.
        centres = np.array([[-1., 0., 0.], [1., 0., 0.]])
        centre = np.zeros((1, 3))
        def preview(h):
            mass = np.array([[-h, 0., 0.], [1., 0., 0.]])
            geom = (np.arange(2), centres, mass, np.ones(2), centre,
                    np.array([[1.,0.,0.]]), centre, np.array([0]), centre)
            return _quality(geom, np.array([0]), np.array([1]), centres.copy(), mass.copy(), np.ones(2))
        self.assertAlmostEqual(preview(.02)[0][0], .02/1.02)
        with self.assertRaises(InvalidPortSupport) as error:
            preview(-.01)
        self.assertEqual(error.exception.cells.tolist(), [0,1])

    def test_reject_only_incident_free_displacements(self):
        p = np.array([[1.,-2.,3.], [4.,-2.,5.], [6.,-2.,7.]])
        x = p.copy()
        fixed = {1}
        local = {i: row.copy() for i,row in enumerate(p)}
        before = {i: row[[0,2]]+.01 for i,row in enumerate(p)}
        def restore():
            return _restore_port_vertices(p,x,before,local,{0,1},fixed)
        self.assertEqual(restore(), [0])
        np.testing.assert_allclose(p, [[1.01,-2.,3.01],[4.,-2.,5.],[6.,-2.,7.]])
        np.testing.assert_array_equal(p,x)
        np.testing.assert_array_equal(p[0],local[0])
        self.assertEqual(restore(), [])

    def test_actual_intersection_is_propagated(self):
        p = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
        c = Cuts(p)
        c.register([0, 1, 2, 3], 0.0)
        groups = list(c.split([0, 1, 2, 3], 0.0, [("flow", sh.box(-1.0, -1.0, 0.37, 2.0))], "solid"))
        self.assertEqual({name for name, _ in groups}, {"flow", "solid"})
        points = np.vstack([p, c.added])
        self.assertAlmostEqual(sum(sh.Polygon(points[f][:, [0, 2]]).area for _, f in groups), 1.0)
        (node,) = c.edges[0, 1]
        self.assertEqual(c.propagate([1, 0, 4]), [1, node, 0, 4])
        self.assertTrue(all(node in row for _, row in groups))

    def test_weight_is_not_the_volume_centroid(self):
        # Left box thickness 0.06, right 1. Additional collinear edge
        # vertices change the interpolation weight, not the two volumes.
        p = np.array(
            [[x, y, z] for x in [-0.06, 0.0, 1.0] for y, z in [(0, 0), (1, 0), (1, 1), (0, 1)]]
            + [[1.0, 0.3, 0.0], [1.0, 0.7, 0.0]]
        )
        rows = [[4, 5, 6, 7], [0, 3, 2, 1], [8, 9, 10, 11]]
        for b in [0, 4]:
            for i in range(4):
                j = (i + 1) % 4
                rows.append([b + i, b + j, b + 4 + j, b + 4 + i])
        o = np.array([0, 0, 1] + [0] * 4 + [1] * 4)
        n = np.array([1] + [-1] * 10)

        def measure(r):
            g = _geometry(p, r, o, n, np.ones(2, bool), 2)
            weight = _quality(g, o, n, np.zeros((2, 3)), np.zeros((2, 3)), np.zeros(2))[0]
            return weight[0], g[2], g[3]

        a = measure(rows)
        rows[2] = [8, 12, 13, 9, 10, 11]
        rows[7] = [4, 5, 9, 13, 12, 8]
        b = measure(rows)
        np.testing.assert_allclose(a[1], b[1], atol=1.0e-13)
        np.testing.assert_allclose(a[2], b[2], atol=1.0e-13)
        self.assertGreater(a[0], 0.05)
        self.assertLess(b[0], 0.05)

    def test_coalescing_never_crosses_owner_or_patch(self):
        p = np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 0.0, 1.0],
                [0.0, 0.0, 1.0],
                [0.04, 0.0, 0.0],
                [0.0, 0.0, 0.04],
            ]
        )
        a = (0, [0, 4, 5])
        b = (1, [4, 1, 2, 3, 5])
        c = {0: np.array([0.5, 0.1, 0.5])}
        for keys, o in [({"a": [a], "b": [b]}, [0, 0]), ({"a": [a, b]}, [0, 1])]:
            self.assertEqual(coalesce(keys, o, p, c, {0, 1}), 0)
        both = {"flow": [a, b]}
        self.assertEqual(coalesce(both, [0, 0], p, c, {0, 1}), 1)
        self.assertEqual(set(both["flow"][0][1]), set(range(6)))


if __name__ == "__main__":
    unittest.main()
