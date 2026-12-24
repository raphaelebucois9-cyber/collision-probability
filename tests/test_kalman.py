import numpy as np
from pc.kalman import kf_predict, kf_update


def test_kalman_1d_worked_example():
    """Exemple à la main : (position, vitesse), mesure de la position seule."""
    F = np.array([[1.0, 1.0], [0.0, 1.0]])
    H = np.array([[1.0, 0.0]])
    R = np.array([[25.0]])
    x = np.array([0.0, 10.0])
    P = np.diag([100.0, 4.0])
    for z, sigma_pos in [(13.0, 4.49), (19.0, 3.56)]:
        x, P = kf_predict(x, P, F)
        x, P, _, _ = kf_update(x, P, np.array([z]), lambda s: H @ s, H, R)
        assert abs(np.sqrt(P[0, 0]) - sigma_pos) < 0.01
    assert abs(x[0] - 20.74) < 0.01 and abs(x[1] - 9.77) < 0.01


def test_gain_is_weight_of_measurement_in_scalar_case():
    # prédiction 10 +- 10, mesure 13 +- 5 : K = 100 / 125 = 0.8, résultat 12.4
    x, P, _, S = kf_update(np.array([10.0]), np.array([[100.0]]), np.array([13.0]),
                           lambda s: s, np.eye(1), np.array([[25.0]]))
    assert abs(x[0] - 12.4) < 1e-12 and abs(P[0, 0] - 20.0) < 1e-12 and abs(S[0, 0] - 125.0) < 1e-12


def test_covariance_shrinks_after_update_and_grows_after_predict():
    F = np.array([[1.0, 10.0], [0.0, 1.0]])
    P = np.diag([4.0, 1.0])
    _, P_pred = kf_predict(np.zeros(2), P, F)
    assert P_pred[0, 0] > P[0, 0]
    H = np.array([[1.0, 0.0]])
    _, P_new, _, _ = kf_update(np.zeros(2), P_pred, np.array([0.0]), lambda s: H @ s, H, np.array([[1.0]]))
    assert P_new[0, 0] < P_pred[0, 0]
    assert np.allclose(P_new, P_new.T)


def test_radar_2d_polar_example():
    """Exemple (distance, angle) : objet à 50 km, 2 mesures espacées de 10 s."""
    dt = 10.0
    F = np.array([[1, 0, dt, 0], [0, 1, 0, dt], [0, 0, 1, 0], [0, 0, 0, 1.0]])
    Rm = np.diag([20.0**2, np.radians(0.05)**2])

    def h(s):
        return np.array([np.hypot(s[0], s[1]), np.arctan2(s[1], s[0])])

    def jac(s):
        r2 = s[0]**2 + s[1]**2
        r = np.sqrt(r2)
        return np.array([[s[0] / r, s[1] / r, 0, 0], [-s[1] / r2, s[0] / r2, 0, 0]])

    z0 = np.array([50015.0, np.radians(53.16447982186383)])
    z1 = np.array([50202.0503, np.radians(51.85189971689902)])
    rho, th = z0
    x = np.array([rho * np.cos(th), rho * np.sin(th), 0.0, 0.0])
    J = np.array([[np.cos(th), -rho * np.sin(th)], [np.sin(th), rho * np.cos(th)]])
    P = np.zeros((4, 4))
    P[:2, :2] = J @ Rm @ J.T
    P[2:, 2:] = np.diag([200.0**2, 200.0**2])
    x, P = kf_predict(x, P, F)
    x, P, _, _ = kf_update(x, P, z1, h, jac(x), Rm)
    assert np.allclose(x, [31013.7, 39493.1, 102.83, -53.66], atol=0.2)
    assert abs(np.sqrt(P[2, 2]) - 5.22) < 0.05
