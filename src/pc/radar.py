"""Radar au sol : mesure (distance, azimut, élévation) d'un objet en orbite.

C'est la fonction h du filtre de Kalman pour l'orbite : elle traduit un état
inertiel (position, vitesse) dans la "langue" du radar.

Simplifications : Terre sphérique (rayon R_EARTH), station au niveau de la mer,
rotation de la Terre autour de l'axe z à vitesse constante, repère inertiel
aligné avec le repère terrestre à t = 0.
"""
import numpy as np
from pc.propagation import R_EARTH

OMEGA_EARTH = 7.2921159e-5      # vitesse de rotation de la Terre (rad/s)


def station_frame(lat, lon, t):
    """Position inertielle de la station et ses axes locaux (est, nord, vertical).

    lat, lon : latitude et longitude de la station (rad)
    t        : temps depuis t = 0 (s) ; la station tourne avec la Terre
    retour   : (r_station (3,), axes (3, 3) dont les lignes sont est, nord, vertical)
    """
    lon_t = lon + OMEGA_EARTH * t                                    # longitude inertielle à l'instant t
    cl, sl = np.cos(lat), np.sin(lat)
    co, so = np.cos(lon_t), np.sin(lon_t)
    up = np.array([cl * co, cl * so, sl])                            # vertical local, (3,)
    east = np.array([-so, co, 0.0])                                  # vers l'est, (3,)
    north = np.cross(up, east)                                       # vers le nord, (3,)
    return R_EARTH * up, np.vstack([east, north, up])                # (3,), (3, 3)


def radar_measurement(state, t, lat, lon):
    """Mesure attendue h(x) : (distance, azimut, élévation).

    state  : état inertiel (x, y, z, vx, vy, vz), (6,) en m et m/s
    retour : (distance en m, azimut en rad compté du nord vers l'est, élévation en rad), (3,)
    """
    r_station, axes = station_frame(lat, lon, t)
    d = np.asarray(state[:3], float) - r_station                    # vecteur station -> objet, (3,)
    e, n, u = axes @ d                                               # composantes est, nord, vertical, (3,)
    rho = np.linalg.norm(d)                                          # distance
    az = np.arctan2(e, n) % (2 * np.pi)                              # azimut dans [0, 2 pi[
    el = np.arcsin(u / rho)                                          # élévation (> 0 : au-dessus de l'horizon)
    return np.array([rho, az, el])


def radar_jacobian(state, t, lat, lon, eps=1.0):
    """Matrice H = d(mesure)/d(état), par différences finies centrées.

    Les colonnes de vitesse sont nulles : le radar ne mesure pas la vitesse.
    retour : H, (3, 6)
    """
    state = np.asarray(state, float)
    H = np.zeros((3, 6))
    for j in range(3):                                               # seulement les 3 positions
        dx = np.zeros(6)
        dx[j] = eps
        diff = radar_measurement(state + dx, t, lat, lon) - radar_measurement(state - dx, t, lat, lon)
        diff[1] = (diff[1] + np.pi) % (2 * np.pi) - np.pi            # l'azimut peut passer de 359° à 1°
        H[:, j] = diff / (2 * eps)
    return H


def radar_residual(z, z_pred):
    """Innovation z - z_pred, avec l'écart d'azimut ramené dans [-pi, pi]."""
    y = np.asarray(z, float) - np.asarray(z_pred, float)            # (3,)
    y[1] = (y[1] + np.pi) % (2 * np.pi) - np.pi                      # 359,9° contre 0,1° = -0,2°, pas 359,8°
    return y