"""Filtre de Kalman (étape 2) : prédiction et mise à jour.

Le filtre alterne deux étapes :
  - prédiction : on fait avancer l'état et sa covariance (P grossit) ;
  - mise à jour : une mesure arrive, on corrige l'état (P diminue).

Les fonctions ne savent rien de l'orbite : la dynamique (F ou Phi) et la
mesure (h, H) sont passées en argument. Le même code sert pour un exemple
1D, pour le radar 2D et pour l'EKF orbital.
"""
import numpy as np


def kf_predict(x, P, F, Q=None, x_pred=None):
    """Étape de prédiction.

    x      : état estimé, (n,)
    P      : covariance de l'état, (n, n)
    F      : matrice de propagation (Phi pour une orbite), (n, n)
    Q      : bruit de modèle (ce qu'on ignore de la dynamique), (n, n) ; None = 0
    x_pred : état propagé s'il est calculé à part (RK4 non linéaire) ; sinon F @ x
    retour : (x_pred, P_pred) avec P_pred = F P F^T + Q
    """
    x_pred = F @ x if x_pred is None else np.asarray(x_pred, float)   # état prédit, (n,)
    P_pred = F @ P @ F.T                                              # la covariance grossit, (n, n)
    if Q is not None:
        P_pred = P_pred + Q                                           # + bruit de modèle, (n, n)
    return x_pred, P_pred


def kf_update(x_pred, P_pred, z, h, H, R, residual=None):
    """Étape de mise à jour avec une mesure z.

    x        : état prédit, (n,)
    P        : covariance prédite, (n, n)
    z        : mesure reçue, (m,)
    h        : fonction état -> mesure attendue, h(x) de forme (m,)
    H        : matrice de mesure (dérivée de h en x), (m, n)
    R        : covariance du bruit de mesure (précision de l'instrument), (m, m)
    residual : fonction (z, z_attendu) -> innovation, pour gérer par exemple
               les angles (écart ramené dans [-pi, pi]) ; None = simple différence
    retour   : (x_new, P_new, innovation y, covariance de l'innovation S)
    """

    z_pred = h(x_pred)                                   # mesure attendue si x_pred était exact, (m,)
    y = (z - z_pred) if residual is None else residual(z, z_pred)   # innovation, (m,)
    S = H @ P_pred @ H.T + R                             # (m, m)
    K = P_pred @ H.T @ np.linalg.inv(S)                  # (n, m)
    x_new = x_pred + K @ y                               # état après la mesure, (n,)
    I_KH = np.eye(len(x_pred)) - K @ H                   # (n, n)
    P_new = I_KH @ P_pred @ I_KH.T + K @ R @ K.T         # (n, n)
    return x_new, P_new, y, S