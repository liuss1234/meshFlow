from __future__ import annotations

import numpy as np
import pytest

from meshflow import polymesh


def test_native_face_geometry_matches_python() -> None:
    native = pytest.importorskip("meshflow._meshflow_native")

    points = np.asarray(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.2],
            [0.0, 1.0, 0.1],
            [2.0, 0.0, 1.0],
        ]
    )
    for face in ([0, 1, 2, 3], [1, 4, 2]):
        centroid_native, normal_native, area_native = native.face_geometry(points, face)
        centroid_python, normal_python, area_python = polymesh._face_geometry_python(points, face)

        np.testing.assert_allclose(centroid_native, centroid_python, atol=1e-12)
        np.testing.assert_allclose(normal_native, normal_python, atol=1e-12)
        assert area_native == pytest.approx(area_python, abs=1e-12)

    assert native.version()
