"""Probabilité de collision 2D (méthode de Foster & Estes, 1992).

Dans le plan de rencontre, la position relative suit une loi normale
N(miss_2d, C_2d). Il y a collision si elle tombe dans le disque de rayon
R = R1 + R2 (rayon combiné), centré sur l'origine :

    Pc = intégrale sur le disque de la densité gaussienne 2D.
"""
import numpy as np
from scipy.integrate import dblquad

from pc.encounter import project_to_encounter_plane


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