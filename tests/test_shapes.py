import numpy as np
from pc.foster import pc_foster_2d, pc_foster_polygon
from pc.shapes import (combined_hard_body, minkowski_sum, polygon_area,
                       projected_silhouette, rotation_matrix)


def _disk(R, n=128):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return R * np.c_[np.cos(t), np.sin(t)]


def test_polygon_pc_matches_disk_foster():
    C = np.diag([30.0**2, 80.0**2])
    miss = np.array([40.0, 20.0])
    ref = pc_foster_2d(miss, C, 10.0)
    assert abs(pc_foster_polygon(miss, C, _disk(10.0), 400) / ref - 1) < 1e-2


def test_box_silhouette_area_depends_on_orientation():
    I = np.eye(3)
    assert abs(polygon_area(projected_silhouette((2, 2, 12), I, I)) - 4.0) < 1e-9     # dans l'axe
    att = rotation_matrix([0, 1, 0], np.pi / 2)
    assert abs(polygon_area(projected_silhouette((2, 2, 12), att, I)) - 24.0) < 1e-9  # de côté


def test_minkowski_of_two_disks_is_disk_of_summed_radius():
    area = polygon_area(minkowski_sum(_disk(10.0), _disk(10.0)))
    assert abs(area / (np.pi * 20.0**2) - 1) < 1e-2


def test_equal_area_disk_is_exact_when_diluted():
    I = np.eye(3)
    poly = combined_hard_body((2, 2, 12), rotation_matrix([0, 1, 0], 0.8), (1, 1, 1), I, I)
    C = np.diag([200.0**2, 200.0**2])       # sigma >> taille du corps
    R_eq = np.sqrt(polygon_area(poly) / np.pi)
    miss = np.array([100.0, 0.0])
    assert abs(pc_foster_2d(miss, C, R_eq) / pc_foster_polygon(miss, C, poly, 400) - 1) < 1e-2
    