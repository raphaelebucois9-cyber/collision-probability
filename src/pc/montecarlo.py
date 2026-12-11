"""Validation de Foster par Monte Carlo.

Principe : on tire au hasard des positions selon les covariances, on compte
la fraction de tirages qui aboutissent à une collision. C'est une estimation
directe de Pc, sans intégrale, qui sert de référence indépendante.
"""
import numpy as np


def _estimate(hits, n):
    """Pc estimée et son erreur standard (loi binomiale)."""
    pc = hits / n
    std_err = np.sqrt(pc * (1.0 - pc) / n)
    return pc, std_err


def pc_montecarlo_2d(miss_2d, cov_2d, hard_body_radius, n=1_000_000, seed=None):
    """Monte Carlo dans le plan de rencontre.

    On tire la position relative vraie ~ N(miss_2d, cov_2d) et on compte
    les tirages situés dans le disque de rayon R. Valide l'intégrale de Foster.
    """
    rng = np.random.default_rng(seed)   # créer un générateur de nombre aléatoire
    pts = rng.multivariate_normal(miss_2d, cov_2d, size=n)  #création d'un tableau de taille (n,2) dont les paramètres suivent la loi normale suivante
    hits = np.count_nonzero(np.hypot(pts[:, 0], pts[:, 1]) <= hard_body_radius) #comptage de toutes les collisions
    return _estimate(hits, n)


def pc_montecarlo_3d(r1, v1, C1, r2, v2, C2, hard_body_radius,
                     n=1_000_000, seed=None):
    """Monte Carlo en 3D, sans passer par le plan de rencontre.

    On tire les positions vraies des deux objets (vitesses supposées connues),
    puis on calcule, pour chaque tirage, la distance minimale atteinte par
    un mouvement relatif rectiligne. Valide aussi la projection 3D -> 2D.
    """
    rng = np.random.default_rng(seed)
    p1 = rng.multivariate_normal(r1, C1, size=n)
    p2 = rng.multivariate_normal(r2, C2, size=n)
    r_rel = p2 - p1                                        # (n, 3)

    v_rel = np.asarray(v2, float) - np.asarray(v1, float)
    z = v_rel / np.linalg.norm(v_rel)
    along = r_rel @ z                                      # composante selon z
    r_perp = r_rel - along[:, None] * z                    # distance au CPA
    miss = np.linalg.norm(r_perp, axis=1)

    hits = np.count_nonzero(miss <= hard_body_radius)
    return _estimate(hits, n)