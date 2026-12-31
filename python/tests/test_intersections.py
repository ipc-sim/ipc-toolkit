import numpy as np

from find_ipctk import ipctk


def test_segment_segment_intersect():
    assert ipctk.segment_segment_intersect(
        np.array([-1, 0]), np.array([1, 0]), np.array([0, -1]), np.array([0, 1]))

def test_edge_triangle_intersection():
    t0 = np.array([-1.0, -1.0, 0.0])
    t1 = np.array([1.0, -1.0, 0.0])
    t2 = np.array([0.0, 1.0, 0.0])

    # Vertical edge through the interior.
    e0 = np.array([0.1, -0.3, -2.0])
    e1 = np.array([0.1, -0.3, 1.0])

    intersects, u, v, t = ipctk.edge_triangle_intersection(e0, e1, t0, t1, t2)
    assert intersects
    assert u >= 0 and v >= 0 and u + v <= 1 + 1e-12
    assert 0 <= t <= 1

    # The two parameterizations of the hit point must agree.
    p_tri = t0 + u * (t1 - t0) + v * (t2 - t0)
    p_edge = e0 + t * (e1 - e0)
    assert np.linalg.norm(p_tri - p_edge) < 1e-12

    # Consistent with the boolean-only predicate.
    assert intersects == ipctk.is_edge_intersecting_triangle(
        e0, e1, t0, t1, t2)


def test_edge_triangle_intersection_miss():
    t0 = np.array([-1.0, -1.0, 0.0])
    t1 = np.array([1.0, -1.0, 0.0])
    t2 = np.array([0.0, 1.0, 0.0])

    # Edge entirely on one side of the triangle's plane.
    intersects, u, v, t = ipctk.edge_triangle_intersection(
        np.array([0.0, 0.0, 0.5]), np.array([0.0, 0.0, 1.5]), t0, t1, t2)
    assert not intersects
    assert np.isnan([u, v, t]).all()

    # Edge crosses the plane, but outside the triangle.
    intersects, u, v, t = ipctk.edge_triangle_intersection(
        np.array([5.0, 5.0, -1.0]), np.array([5.0, 5.0, 1.0]), t0, t1, t2)
    assert not intersects
    assert np.isnan([u, v, t]).all()


def test_edge_triangle_intersection_coplanar():
    t0 = np.array([-3.0, 1.0, 0.0])
    t1 = np.array([1.0, 3.0, 0.0])
    t2 = np.array([-2.0, -2.0, 0.0])
    e0 = np.array([2.0, 2.0, 0.0])
    e1 = np.array([-1.0, 0.0, 0.0])

    for a, b in ((e0, e1), (e1, e0)):
        intersects, u, v, t = ipctk.edge_triangle_intersection(
            a, b, t0, t1, t2)
        assert intersects
        assert np.isnan([u, v, t]).all()
        assert ipctk.is_edge_intersecting_triangle(a, b, t0, t1, t2)

    # A single coplanar contact still follows the NaN convention.
    intersects, u, v, t = ipctk.edge_triangle_intersection(
        np.array([-4.0, 1.0, 0.0]), t0, t0, t1, t2)
    assert intersects
    assert np.isnan([u, v, t]).all()

    # Disjoint coplanar edge must return False with NaN coordinates.
    de0 = np.array([5.0, 5.0, 0.0])
    de1 = np.array([6.0, 5.0, 0.0])
    for a, b in ((de0, de1), (de1, de0)):
        intersects, u, v, t = ipctk.edge_triangle_intersection(
            a, b, t0, t1, t2)
        assert not intersects
        assert np.isnan([u, v, t]).all()
        assert not ipctk.is_edge_intersecting_triangle(a, b, t0, t1, t2)


def test_edge_triangle_intersection_nearly_coplanar():
    t0 = np.zeros(3)
    t1 = np.array([2.0, 0.0, 2.0])
    t2 = np.array([0.0, 2.0, 2.0])
    e0 = np.array([0.3, -0.1, 0.2])
    e1 = np.array([1.1, 0.2, 1.3])

    for a, b, expected_t in ((e0, e1, 1 / 3), (e1, e0, 2 / 3)):
        intersects, u, v, t = ipctk.edge_triangle_intersection(
            a, b, t0, t1, t2)
        assert intersects
        assert v == 0.0
        np.testing.assert_allclose(
            [u, t], [17 / 60, expected_t], rtol=0, atol=1e-14)
        np.testing.assert_allclose(
            a + t * (b - a), u * t1 + v * t2, rtol=0, atol=1e-14)


def test_edge_triangle_intersection_transverse_boundary():
    t0 = np.array([0.0, 0.0, 0.0])
    t1 = np.array([2.0, 0.0, 0.0])
    t2 = np.array([-3.0, -3.0, -3.0])
    e0 = np.array([-2.0, -3.0, 1.0])
    e1 = np.array([4.0, 3.0, -1.0])

    for a, b in ((e0, e1), (e1, e0)):
        intersects, u, v, t = ipctk.edge_triangle_intersection(
            a, b, t0, t1, t2)
        assert intersects
        assert ipctk.is_edge_intersecting_triangle(a, b, t0, t1, t2)
        assert np.isclose(u, 0.5, atol=1e-12)
        assert v == 0.0
        assert np.isclose(t, 0.5, atol=1e-12)
