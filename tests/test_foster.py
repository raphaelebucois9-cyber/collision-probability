import numpy as np
from pc.foster import pc_foster_2d, pc_foster


def test_isotropic_centered_matches_closed_form():
    # Covariance isotrope sigma^2 * I et distance de manque nulle :
    # Pc = 1 - exp(-R^2 / (2 sigma^2)) (loi de Rayleigh)
    sigma, R = 100.0, 20.0
    pc = pc_foster_2d([0.0, 0.0], sigma**2 * np.eye(2), R)
    assert np.isclose(pc, 1 - np.exp(-R**2 / (2 * sigma**2)), rtol=1e-6)


def test_small_object_approximation():
    # Objet petit devant l'incertitude : Pc ≈ pi R^2 * densité au centre du disque
    miss = np.array([500.0, 0.0])
    cov = np.diag([300.0**2, 100.0**2])
    R = 1.0
    density = np.exp(-0.5 * miss @ np.linalg.inv(cov) @ miss) / (
        2 * np.pi * np.sqrt(np.linalg.det(cov)))
    assert np.isclose(pc_foster_2d(miss, cov, R), np.pi * R**2 * density, rtol=1e-3)


def test_pc_is_a_probability_and_decreases_with_miss_distance():
    cov = np.diag([200.0**2, 50.0**2])
    pcs = [pc_foster_2d([d, 0.0], cov, 10.0) for d in (0.0, 200.0, 500.0)]
    assert all(0.0 <= p <= 1.0 for p in pcs)
    assert pcs[0] > pcs[1] > pcs[2]


def test_full_pipeline_runs():
    r1 = np.array([7000e3, 0.0, 0.0]);   v1 = np.array([0.0, 7.5e3, 0.0])
    r2 = np.array([7000e3, 0.0, 200.0]); v2 = np.array([0.0, 0.0, 7.5e3])
    C = np.diag([100.0**2, 300.0**2, 100.0**2])
    pc = pc_foster(r1, v1, C, r2, v2, C, hard_body_radius=10.0)
    assert 0.0 < pc < 1.0