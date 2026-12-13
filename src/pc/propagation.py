"""Propagation d'orbites : modèle à deux corps + J2, intégrateur RK4.

On remplace l'hypothèse « mouvement rectiligne » par la vraie dynamique
orbitale. Toutes les fonctions travaillent sur des tableaux d'états de forme
(n, 6) : on propage n objets (ou n tirages Monte Carlo) en même temps.

État d'un objet : (x, y, z, vx, vy, vz) dans le repère ECI, en m et m/s.
"""
import numpy as np

MU = 3.986004418e14      # constante gravitationnelle de la Terre (m^3/s^2)
R_EARTH = 6378137.0      # rayon équatorial de la Terre (m)
J2 = 1.08262668e-3       # coefficient d'aplatissement de la Terre (sans unité)


def acceleration(r, use_j2=True):
    """Accélération gravitationnelle (deux corps + J2 en option).

    r      : positions, tableau (n, 3) en m
    retour : accélérations, tableau (n, 3) en m/s^2
    """
    r_norm = np.linalg.norm(r, axis=1, keepdims=True)   # distance au centre de la Terre, (n, 1)

    # terme principal (deux corps) : a = -mu * r / |r|^3, dirigé vers le centre de la Terre
    a = -MU * r / r_norm**3                             # (n, 3)

    if use_j2:
        # perturbation due à l'aplatissement de la Terre (terme J2)
        x, y, z = r[:, 0:1], r[:, 1:2], r[:, 2:3]       # chaque composante, (n, 1)
        k = 1.5 * J2 * MU * R_EARTH**2 / r_norm**5      # facteur commun, (n, 1)
        s = 5.0 * z**2 / r_norm**2                      # 5 z^2 / r^2, (n, 1)
        a = a + k * np.hstack([x * (s - 1.0),           # hstack recolle les 3 colonnes -> (n, 3)
                               y * (s - 1.0),
                               z * (s - 3.0)])
    return a


def state_derivative(states, use_j2=True):
    """Dérivée de l'état : d(r)/dt = v et d(v)/dt = a(r).

    states : tableau (n, 6) ; retour : tableau (n, 6)
    """
    r = states[:, :3]                                   # positions, (n, 3)
    v = states[:, 3:]                                   # vitesses, (n, 3)
    return np.hstack([v, acceleration(r, use_j2)])      # (n, 6), on retourne la dérivée de la position(vitesse) et de la vitesse(accélération)


def rk4_step(states, dt, use_j2=True):
    """Un pas de Runge-Kutta d'ordre 4 de durée dt (s).

    states : tableau (n, 6) ; retour : tableau (n, 6) à l'instant t + dt
    """
    k1 = state_derivative(states, use_j2)                    # pente au début du pas
    k2 = state_derivative(states + 0.5 * dt * k1, use_j2)    # pente au milieu (estimée avec k1)
    k3 = state_derivative(states + 0.5 * dt * k2, use_j2)    # pente au milieu (estimée avec k2)
    k4 = state_derivative(states + dt * k3, use_j2)          # pente à la fin du pas
    return states + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)   # moyenne pondérée des pentes


def propagate(states, duration, dt, use_j2=True):
    """Propage les états sur une durée donnée (positive ou négative).

    states   : tableau (n, 6) ou vecteur (6,)
    duration : durée de propagation (s) ; négative pour remonter le temps
    dt       : pas de temps (s), toujours positif
    retour   : états finaux, même forme que l'entrée
    """
    single = np.ndim(states) == 1                       # un seul état (6,) ?
    s = np.atleast_2d(np.asarray(states, float))        # on travaille toujours en (n, 6)

    n_steps = int(np.ceil(abs(duration) / dt))          # nombre de pas
    h = duration / n_steps if n_steps > 0 else 0.0      # pas exact, avec le signe de duration
    for _ in range(n_steps):
        s = rk4_step(s, h, use_j2)
    return s[0] if single else s