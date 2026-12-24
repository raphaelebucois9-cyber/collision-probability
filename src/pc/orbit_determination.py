"""Détermination d'orbite par filtre de Kalman étendu (EKF) avec un radar au sol.

On relie trois briques déjà codées :
  - propagation.py : dynamique (Newton + J2, RK4) et matrice Phi ;
  - radar.py       : mesure (distance, azimut, élévation) et matrice H ;
  - kalman.py      : prédiction et mise à jour.
"""
import numpy as np
from pc.kalman import kf_predict, kf_update
from pc.propagation import propagate, state_transition_matrix
from pc.radar import radar_jacobian, radar_measurement, radar_residual


def simulate_pass(x_true0, times, lat, lon, R, rng, min_elevation=np.radians(10.0), dt_int=10.0):
    """Simule la vérité et les mesures bruitées d'un radar.

    x_true0 : vrai état à t = 0, (6,)
    times   : instants de mesure possibles (s), (k,)
    R       : covariance du bruit radar, (3, 3)
    retour  : (instants visibles (k',), vrais états (k', 6), mesures bruitées (k', 3))
              seuls les instants où le satellite est à plus de min_elevation sont gardés
    """
    t_prev, x = 0.0, np.asarray(x_true0, float)
    t_keep, x_keep, z_keep = [], [], []
    for t in times:
        x = propagate(x, t - t_prev, dt_int)                      # vrai état à l'instant t, (6,)
        t_prev = t
        z_true = radar_measurement(x, t, lat, lon)                 # mesure parfaite, (3,)
        if z_true[2] < min_elevation:                              # sous l'horizon (ou trop bas) : pas de mesure
            continue
        noise = rng.multivariate_normal(np.zeros(3), R)            # bruit du radar, (3,)
        t_keep.append(t)
        x_keep.append(x.copy())
        z_keep.append(z_true + noise)
    return np.array(t_keep), np.array(x_keep), np.array(z_keep)


def process_noise(dt, q):
    """Bruit de modèle Q pour une accélération aléatoire de densité q (m²/s³).

    Représente tout ce que la dynamique ignore (traînée, pression de radiation...).
    retour : Q, (6, 6)
    """
    I3 = np.eye(3)
    return q * np.block([[dt**3 / 3 * I3, dt**2 / 2 * I3],
                         [dt**2 / 2 * I3, dt * I3]])


def ekf_orbit(x0, P0, t0, times, measurements, lat, lon, R, q=0.0, dt_int=10.0):
    """Filtre de Kalman étendu sur une série de mesures radar.

    x0, P0       : état estimé et covariance à l'instant t0, (6,) et (6, 6)
    times        : instants des mesures (s), (k,)
    measurements : mesures (distance, azimut, élévation), (k, 3)
    q            : densité du bruit de modèle (0 = dynamique supposée parfaite)
    retour       : (états estimés (k, 6), covariances (k, 6, 6), innovations normalisées (k,))
                   l'innovation normalisée y^T S^-1 y vaut 3 en moyenne si le filtre est cohérent
    """
    x, P, t_prev = np.asarray(x0, float), np.asarray(P0, float), t0
    xs, Ps, nis = [], [], []
    for t, z in zip(times, measurements):
        dt = t - t_prev
        # 1) prédiction : l'état suit la vraie dynamique, la covariance suit Phi
        phi = state_transition_matrix(x, dt, dt_int)               # (6, 6)
        Q = process_noise(dt, q) if q > 0 else None
        x, P = kf_predict(x, P, phi, Q, x_pred=propagate(x, dt, dt_int))
        # 2) mise à jour avec la mesure radar
        h = lambda s, t=t: radar_measurement(s, t, lat, lon)       # état -> (distance, azimut, élévation)
        H = radar_jacobian(x, t, lat, lon)                         # (3, 6)
        x, P, y, S = kf_update(x, P, z, h, H, R, residual=radar_residual)
        xs.append(x.copy())
        Ps.append(P.copy())
        nis.append(float(y @ np.linalg.solve(S, y)))               # innovation normalisée (Mahalanobis²)
        t_prev = t
    return np.array(xs), np.array(Ps), np.array(nis)