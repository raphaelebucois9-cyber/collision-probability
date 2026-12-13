import numpy as np
from pc.propagation import MU, propagate


def circular_orbit_state(radius):
    """État (6,) d'une orbite circulaire équatoriale de rayon donné (m)."""
    v = np.sqrt(MU / radius)                         # vitesse circulaire (m/s)
    return np.array([radius, 0.0, 0.0, 0.0, v, 0.0])


def test_two_body_circular_orbit_returns_after_one_period():
    # Sans J2, une orbite circulaire revient à son point de départ après une période.
    radius = 7000e3
    period = 2 * np.pi * np.sqrt(radius**3 / MU)     # troisième loi de Kepler (s)
    s0 = circular_orbit_state(radius)
    s1 = propagate(s0, period, dt=10.0, use_j2=False)
    assert np.linalg.norm(s1[:3] - s0[:3]) < 1.0     # écart de position < 1 m


def test_two_body_energy_is_conserved():
    # Énergie mécanique spécifique E = v^2/2 - mu/r : constante sans perturbation.
    s0 = np.array([7000e3, 0.0, 0.0, 0.0, 7.6e3, 1.0e3])     # orbite elliptique inclinée
    def energy(s):
        return 0.5 * np.dot(s[3:], s[3:]) - MU / np.linalg.norm(s[:3])
    s1 = propagate(s0, 3000.0, dt=5.0, use_j2=False)
    assert abs(energy(s1) - energy(s0)) / abs(energy(s0)) < 1e-9


def test_backward_then_forward_returns_to_start():
    # Remonter le temps puis revenir doit redonner l'état de départ (avec J2).
    s0 = np.array([7000e3, 0.0, 0.0, 0.0, 7.5e3, 0.0])
    s_back = propagate(s0, -600.0, dt=1.0)
    s_again = propagate(s_back, 600.0, dt=1.0)
    assert np.linalg.norm(s_again[:3] - s0[:3]) < 1e-3       # < 1 mm


def test_batch_propagation_matches_single():
    # Propager 3 états d'un coup doit donner la même chose qu'un par un.
    states = np.array([[7000e3, 0.0, 0.0, 0.0, 7.5e3, 0.0],
                       [7000e3, 100.0, 0.0, 0.0, 7.5e3, 1.0],
                       [0.0, 7100e3, 0.0, -7.4e3, 0.0, 0.0]])
    batch = propagate(states, 120.0, dt=1.0)
    for i in range(3):
        assert np.allclose(batch[i], propagate(states[i], 120.0, dt=1.0))