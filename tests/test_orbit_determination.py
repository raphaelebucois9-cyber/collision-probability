import numpy as np
from pc.orbit_determination import ekf_orbit, process_noise, simulate_pass
from pc.propagation import MU, R_EARTH


def _pass_scenario(seed):
    lat, lon = np.radians(43.6), np.radians(1.44)
    r = R_EARTH + 700e3
    la = np.radians(25.0)
    up = np.array([np.cos(la) * np.cos(lon), np.cos(la) * np.sin(lon), np.sin(la)])
    north = np.array([-np.sin(la) * np.cos(lon), -np.sin(la) * np.sin(lon), np.cos(la)])
    x_true0 = np.r_[r * up, np.sqrt(MU / r) * north]
    R = np.diag([10.0**2, np.radians(0.02)**2, np.radians(0.02)**2])
    rng = np.random.default_rng(seed)
    t, xt, z = simulate_pass(x_true0, np.arange(0.0, 1200.0, 10.0), lat, lon, R, rng)
    return lat, lon, R, rng, x_true0, t, xt, z


def test_pass_only_keeps_visible_measurements():
    _, _, _, _, _, t, xt, z = _pass_scenario(0)
    assert len(t) > 20 and np.all(z[:, 2] > np.radians(9.0))     # élévation > 10° (au bruit près)


def test_ekf_shrinks_uncertainty_and_stays_consistent():
    lat, lon, R, rng, x_true0, t, xt, z = _pass_scenario(1)
    P0 = np.diag([1000.0**2] * 3 + [1.0**2] * 3)
    x0 = x_true0 + rng.multivariate_normal(np.zeros(6), P0)
    xs, Ps, nis = ekf_orbit(x0, P0, 0.0, t, z, lat, lon, R)
    sigma_pos = np.sqrt(np.trace(Ps[-1][:3, :3]))
    assert sigma_pos < 300.0                                     # 1700 m au départ -> quelques centaines de m au plus
    e = xs[-1] - xt[-1]
    assert e @ np.linalg.solve(Ps[-1], e) < 22.5                 # erreur compatible avec P (seuil chi2, 6 ddl, 99,9 %)
    assert 1.0 < nis.mean() < 6.0                                # innovations de taille normale (3 en moyenne)


def test_process_noise_is_symmetric_positive():
    Q = process_noise(10.0, 1e-6)
    assert np.allclose(Q, Q.T) and np.all(np.linalg.eigvalsh(Q) >= 0)
