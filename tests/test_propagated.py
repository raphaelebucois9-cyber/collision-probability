import numpy as np

from pc.foster import pc_foster_linearized
from pc.montecarlo import _segment_min_distance, pc_montecarlo_propagated
from pc.propagation import MU, propagate

# --- scénario commun : deux orbites circulaires à 7000 km qui se croisent à 90° ---
VC = np.sqrt(MU / 7000e3)                              # vitesse circulaire, ~7546 m/s
X1_TCA = np.array([7000e3, 0, 0, 0, VC, 0.0])          # objet 1 au TCA, (6,)
X2_TCA = np.array([7000e3 + 100, 0, 0, 0, 0, VC])      # objet 2 au TCA, 100 m plus loin, (6,)
P0 = np.diag([50.0**2] * 3 + [0.05**2] * 3)            # covariance à t0 : 50 m et 5 cm/s par axe, (6, 6)
R = 20.0                                               # rayon combiné (m)


def _states_at_t0(duration):
    """On remonte le temps depuis le TCA pour obtenir les états à t0 = TCA - duration, (6,) chacun."""
    return propagate(X1_TCA, -duration, 30.0), propagate(X2_TCA, -duration, 30.0)


def test_segment_min_distance_middle_and_clipped():
    p0 = np.array([[-1.0, 2.0, 0.0], [1.0, 0.0, 0.0]])  # début des 2 segments, (2, 3)
    p1 = np.array([[1.0, 2.0, 0.0], [2.0, 0.0, 0.0]])   # fin des 2 segments, (2, 3)
    d = _segment_min_distance(p0, p1)                   # (2,)
    # segment 1 : passe à 2 m de l'origine en son milieu
    # segment 2 : s'éloigne, le plus proche est son début (1 m), d'où le clip
    assert np.allclose(d, [2.0, 1.0])


def test_propagated_mc_matches_foster_without_propagation():
    x1, x2 = _states_at_t0(0.0)                         # durée 0 : t0 = TCA
    pc_lin = pc_foster_linearized(x1, P0, x2, P0, 0.0, R, dt=30.0)
    pc_mc, se = pc_montecarlo_propagated(x1, P0, x2, P0, 0.0, R, window=1.0,
                                         n=50_000, seed=1, dt=30.0)
    assert abs(pc_mc - pc_lin) < 4 * se


def test_propagated_mc_matches_linear_for_short_propagation():
    duration = 1800.0                                   # 30 min : le linéaire est encore valable
    x1, x2 = _states_at_t0(duration)
    pc_lin = pc_foster_linearized(x1, P0, x2, P0, duration, R, dt=30.0)
    pc_mc, se = pc_montecarlo_propagated(x1, P0, x2, P0, duration, R, window=2.0,
                                         n=50_000, seed=2, dt=30.0)
    assert abs(pc_mc - pc_lin) < 4 * se