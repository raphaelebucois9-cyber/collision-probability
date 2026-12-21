"""Probabilité de collision 2D (méthode de Foster & Estes, 1992).

Dans le plan de rencontre, la position relative suit une loi normale
N(miss_2d, C_2d). Il y a collision si elle tombe dans le disque de rayon
R = R1 + R2 (rayon combiné), centré sur l'origine :

    Pc = intégrale sur le disque de la densité gaussienne 2D.
"""
import numpy as np
from scipy.integrate import dblquad

from pc.encounter import project_to_encounter_plane
from pc.propagation import propagate, propagate_covariance, state_transition_matrix


def gaussian_pdf_2d(x, y, mean, cov):
    """Densité d'une loi normale 2D au point (x, y)."""
    d = np.array([x - mean[0], y - mean[1]])
    cov_inv = np.linalg.inv(cov)
    norm = 2.0 * np.pi * np.sqrt(np.linalg.det(cov))
    return np.exp(-0.5 * d @ cov_inv @ d) / norm


def pc_foster_2d(miss_2d, cov_2d, hard_body_radius):
    """Pc par intégration numérique de la gaussienne sur le disque de rayon R."""
    R = hard_body_radius
    pc, _ = dblquad(
        lambda y, x: gaussian_pdf_2d(x, y, miss_2d, cov_2d),
        -R, R,                                   # bornes en x
        lambda x: -np.sqrt(R**2 - x**2),         # borne basse en y
        lambda x: np.sqrt(R**2 - x**2),          # borne haute en y
        epsabs=1e-15, epsrel=1e-10,
    )
    return pc


def pc_foster(r1, v1, C1, r2, v2, C2, hard_body_radius):
    """Pc à partir des états (position, vitesse) et covariances 3x3 au TCA."""
    miss_2d, cov_2d = project_to_encounter_plane(r1, v1, C1, r2, v2, C2)
    return pc_foster_2d(miss_2d, cov_2d, hard_body_radius)


def pc_foster_linearized(x1, P1, x2, P2, duration, hard_body_radius, dt=10.0, use_j2=True):
    """Chaîne classique : propagation LINÉAIRE de la covariance (Phi), puis Foster.

    x1, x2   : états estimés à t0, (6,)
    P1, P2   : covariances d'état à t0, (6, 6)
    duration : temps entre t0 et le TCA nominal (s)
    Hypothèse implicite : l'incertitude reste gaussienne (ellipse) au TCA.
    """
    # états nominaux au TCA (vraie dynamique), (6,)
    x1_tca = propagate(x1, duration, dt, use_j2)
    x2_tca = propagate(x2, duration, dt, use_j2)
    # covariances au TCA : P_TCA = Phi P0 Phi^T, (6, 6)
    P1_tca = propagate_covariance(P1, state_transition_matrix(x1, duration, dt, use_j2))
    P2_tca = propagate_covariance(P2, state_transition_matrix(x2, duration, dt, use_j2))
    # Foster utilise positions (3,), vitesses (3,) et le bloc position de la covariance (3, 3)
    return pc_foster(x1_tca[:3], x1_tca[3:], P1_tca[:3, :3],
                     x2_tca[:3], x2_tca[3:], P2_tca[:3, :3], hard_body_radius)


def pc_foster_polygon(miss_2d, cov_2d, polygon, n_grid=600):
    """Pc de Foster avec un corps convexe au lieu d'un disque (somme de Riemann).

    miss_2d : (2,)   cov_2d : (2, 2)
    polygon : sommets du polygone convexe, anti-horaire, (m, 2), centré sur l'objet 1
    n_grid  : points par côté de la grille
    """
    lo, hi = polygon.min(axis=0), polygon.max(axis=0)            # boîte englobante, (2,)
    gx = np.linspace(lo[0], hi[0], n_grid)                       # (n_grid,)
    gy = np.linspace(lo[1], hi[1], n_grid)                       # (n_grid,)
    X, Y = np.meshgrid(gx, gy)                                   # (n_grid, n_grid)
    pts = np.stack([X.ravel(), Y.ravel()], axis=1)               # (n_grid², 2)

    # point dans un polygone convexe anti-horaire : à gauche de chaque arête
    edges = np.roll(polygon, -1, axis=0) - polygon               # (m, 2)
    rel = pts[:, None, :] - polygon[None, :, :]                  # (n_grid², m, 2)
    cross = edges[None, :, 0] * rel[:, :, 1] - edges[None, :, 1] * rel[:, :, 0]   # (n_grid², m)
    inside = np.all(cross >= 0, axis=1)                          # (n_grid²,)

    d = pts[inside] - np.asarray(miss_2d, float)                 # (k, 2)
    inv = np.linalg.inv(cov_2d)                                  # (2, 2)
    expo = np.einsum("ki,ij,kj->k", d, inv, d)                   # Mahalanobis², (k,)
    pdf = np.exp(-0.5 * expo) / (2 * np.pi * np.sqrt(np.linalg.det(cov_2d)))   # (k,)
    cell = (gx[1] - gx[0]) * (gy[1] - gy[0])                     # aire d'une maille, m²
    return float(np.sum(pdf) * cell)