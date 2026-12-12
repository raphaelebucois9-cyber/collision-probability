import numpy as np
from pc.foster import pc_foster_2d, pc_foster
from pc.montecarlo import pc_montecarlo_2d, pc_montecarlo_3d, pc_montecarlo_6d


def test_montecarlo_2d_matches_foster():
    miss = np.array([100.0, 0.0])
    cov = np.diag([150.0**2, 60.0**2])
    R = 50.0
    pc_f = pc_foster_2d(miss, cov, R)
    pc_mc, se = pc_montecarlo_2d(miss, cov, R, n=400_000, seed=0)
    assert abs(pc_mc - pc_f) < 4 * se


def test_montecarlo_3d_matches_foster_with_correlated_covariance():
    r1 = np.array([7000e3, 0.0, 0.0]);   v1 = np.array([0.0, 7.5e3, 0.0])
    r2 = np.array([7000e3, 0.0, 200.0]); v2 = np.array([0.0, 0.0, 7.5e3])
    C1 = np.array([[100.0**2, 3000.0, 0.0],
                   [3000.0, 300.0**2, 2000.0],
                   [0.0, 2000.0, 100.0**2]])
    C2 = np.diag([80.0**2, 250.0**2, 120.0**2])
    R = 60.0
    pc_f = pc_foster(r1, v1, C1, r2, v2, C2, R)
    pc_mc, se = pc_montecarlo_3d(r1, v1, C1, r2, v2, C2, R, n=400_000, seed=1)
    assert abs(pc_mc - pc_f) < 4 * se


def test_seed_makes_result_reproducible():
    args = ([100.0, 0.0], np.diag([150.0**2, 60.0**2]), 50.0)
    a = pc_montecarlo_2d(*args, n=10_000, seed=42)
    b = pc_montecarlo_2d(*args, n=10_000, seed=42)
    assert a == b


def test_montecarlo_6d_reduces_to_foster_when_velocity_error_is_tiny():
    # Si l'incertitude de vitesse est quasi nulle, le Monte Carlo 6D
    # doit retrouver Foster (cas limite des hypothèses de Foster).
    r1 = np.array([7000e3, 0.0, 0.0]);   v1 = np.array([0.0, 7.5e3, 0.0])     # (3,) m et m/s
    r2 = np.array([7000e3, 0.0, 200.0]); v2 = np.array([0.0, 0.0, 7.5e3])
    C = np.diag([100.0**2, 300.0**2, 100.0**2])      # covariance de position, (3, 3) en m^2
    Cv = 1e-8 * np.eye(3)                            # covariance de vitesse, (3, 3) : sigma = 1e-4 m/s
    Z = np.zeros((3, 3))                             # pas de corrélation position-vitesse
    P = np.block([[C, Z], [Z, Cv]])                  # covariance d'état, (6, 6)
    R = 60.0                                         # rayon combiné (m)

    pc_f = pc_foster(r1, v1, C, r2, v2, C, R)
    pc_mc, se = pc_montecarlo_6d(r1, v1, P, r2, v2, P, R, n=400_000, seed=2)
    assert abs(pc_mc - pc_f) < 4 * se                # accord à 4 erreurs standard près