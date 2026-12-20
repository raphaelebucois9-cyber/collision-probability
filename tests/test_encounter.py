import numpy as np
from pc.encounter import (encounter_duration, encounter_frame, project_to_encounter_plane,time_to_closest_approach)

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

def test_zero_miss_gives_valid_frame():
    # Distance de manque nulle : le repère doit rester orthonormé (pas de nan).
    r2_same = r1.copy()                               # les deux objets au même point, (3,)
    R = encounter_frame(r1, v1, r2_same, v2)
    assert np.all(np.isfinite(R))
    assert np.allclose(R @ R.T, np.eye(3))
    C = np.diag([100.0, 400.0, 2500.0])
    miss, _ = project_to_encounter_plane(r1, v1, C, r2_same, v2, C)
    assert np.allclose(miss, 0.0)


def test_time_to_closest_approach():
    # Objet 2 à 500 m "derrière" sur l'axe y, avec 10 m/s de vitesse relative : minimum dans 50 s.
    t = time_to_closest_approach(np.zeros(3), np.zeros(3),
                                 np.array([10.0, -500.0, 0.0]), np.array([0.0, 10.0, 0.0]))
    assert np.isclose(t, 50.0)
    # Si r_rel est perpendiculaire à v_rel, on est déjà au TCA : t* = 0
    r2_tca = r1 + np.array([100.0, 0.0, 0.0])         # écart radial, perpendiculaire à v2 - v1
    assert np.isclose(time_to_closest_approach(r1, v1, r2_tca, v2), 0.0)


def test_encounter_duration():
    # σ = 50 m par axe pour chaque objet : σ combiné le long de v_rel = 50·√2 ≈ 70,7 m.
    # v_rel = 10 m/s, k = 6 : durée = 2·6·70,7 / 10 ≈ 84,9 s.
    C = np.diag([50.0**2] * 3)                                  # (3, 3)
    d = encounter_duration(np.zeros(3), np.zeros(3), C,
                           np.array([100.0, 0.0, 0.0]), np.array([0.0, 10.0, 0.0]), C)
    assert np.isclose(d, 2 * 6 * 50 * np.sqrt(2) / 10)
    # 1000 fois plus rapide : rencontre 1000 fois plus courte
    d_fast = encounter_duration(np.zeros(3), np.zeros(3), C,
                                np.array([100.0, 0.0, 0.0]), np.array([0.0, 1.0e4, 0.0]), C)
    assert np.isclose(d / d_fast, 1000.0)