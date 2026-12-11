import numpy as np
from pc.encounter import encounter_frame, project_to_encounter_plane

r1 = np.array([7000e3, 0.0, 0.0])
v1 = np.array([0.0, 7.5e3, 0.0])
r2 = np.array([7000e3, 100.0, 300.0])
v2 = np.array([0.0, 0.0, 7.5e3])


def test_frame_is_orthonormal():
    R = encounter_frame(r1, v1, r2, v2)
    assert np.allclose(R @ R.T, np.eye(3))
    assert np.isclose(np.linalg.det(R), 1.0)      # trièdre direct


def test_relative_velocity_is_normal_to_plane():
    R = encounter_frame(r1, v1, r2, v2)
    assert np.allclose(R[:2] @ (v2 - v1), 0.0)


def test_miss_vector_along_x():
    C = np.diag([100.0, 400.0, 2500.0])
    miss, C2d = project_to_encounter_plane(r1, v1, C, r2, v2, C)
    assert miss[0] > 0 and np.isclose(miss[1], 0.0, atol=1e-9)
    assert C2d.shape == (2, 2)
    assert np.allclose(C2d, C2d.T)
    assert np.all(np.linalg.eigvalsh(C2d) > 0)