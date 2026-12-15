"""Validation de Foster par Monte Carlo.

Principe : on tire au hasard des positions (et des vitesses) selon les
covariances, on compte la fraction de tirages qui aboutissent à une collision.
C'est une estimation directe de Pc, sans intégrale, qui sert de référence
indépendante de la méthode de Foster.

Trois niveaux de modèle, du plus simple au plus complet :
- pc_montecarlo_2d : dans le plan de rencontre (valide l'intégrale de Foster) ;
- pc_montecarlo_3d : en 3D, vitesses exactes (valide aussi la projection 3D -> 2D) ;
- pc_montecarlo_6d : en 3D, vitesses incertaines (relâche l'hypothèse 3 de Foster).
Dans les deux derniers, le mouvement relatif reste rectiligne.
"""
import numpy as np
from pc.propagation import propagate, rk4_step   # propagation non linéaire de chaque tirage


def _estimate(hits, n):
    """Pc estimée et son erreur standard (loi binomiale)."""
    pc = hits / n
    std_err = np.sqrt(pc * (1.0 - pc) / n)
    return pc, std_err


def _miss_distance(r_rel, v_rel):
    """Distance minimale atteinte par un mouvement relatif rectiligne.

    Pour chaque tirage, la position relative vaut r_rel + v_rel * t (t = temps
    depuis le TCA nominal). On cherche le t qui rend sa norme minimale :
        t* = -(r_rel . v_rel) / (v_rel . v_rel)
    et on renvoie la norme de r_rel + v_rel * t*.

    r_rel : tableau (n, 3), positions relatives (m)
    v_rel : tableau (n, 3) ou vecteur (3,), vitesses relatives (m/s)
    retour : tableau (n,), distance minimale de chaque tirage (m)
    """
    # si v_rel est un seul vecteur (3,), on le répète pour chaque tirage -> (n, 3)
    v_rel = np.broadcast_to(v_rel, r_rel.shape)

    dot_rv = np.sum(r_rel * v_rel, axis=1)           # r_rel . v_rel, forme (n,)
    dot_vv = np.sum(v_rel * v_rel, axis=1)           # v_rel . v_rel, forme (n,)
    t_star = -dot_rv / dot_vv                        # instant du plus proche passage, (n,)

    # t_star[:, None] a la forme (n, 1) : il multiplie chaque ligne de v_rel
    closest = r_rel + v_rel * t_star[:, None]        # position relative au plus proche, (n, 3)
    return np.linalg.norm(closest, axis=1)           # norme de chaque ligne, (n,)


def pc_montecarlo_2d(miss_2d, cov_2d, hard_body_radius, n=1_000_000, seed=None):
    """Monte Carlo dans le plan de rencontre.

    On tire la position relative vraie ~ N(miss_2d, cov_2d) et on compte
    les tirages situés dans le disque de rayon R. Valide l'intégrale de Foster.

    miss_2d : (2,) distance de manque dans le plan (m)
    cov_2d  : (2, 2) covariance dans le plan (m^2)
    """
    rng = np.random.default_rng(seed)                # générateur de nombres aléatoires

    # n positions relatives possibles, tableau de forme (n, 2) : une ligne = (x, y)
    pts = rng.multivariate_normal(miss_2d, cov_2d, size=n)

    # distance de chaque point à l'origine (forme (n,)), comparée au rayon R
    hits = np.count_nonzero(np.hypot(pts[:, 0], pts[:, 1]) <= hard_body_radius)
    return _estimate(hits, n)


def pc_montecarlo_3d(r1, v1, C1, r2, v2, C2, hard_body_radius,
                     n=1_000_000, seed=None):
    """Monte Carlo en 3D, sans passer par le plan de rencontre.

    On tire les positions vraies des deux objets (vitesses supposées connues),
    puis on calcule, pour chaque tirage, la distance minimale atteinte par
    un mouvement relatif rectiligne. Valide aussi la projection 3D -> 2D.

    r1, v1, r2, v2 : (3,) positions (m) et vitesses (m/s) au TCA nominal
    C1, C2         : (3, 3) covariances de position (m^2)
    """
    rng = np.random.default_rng(seed)

    p1 = rng.multivariate_normal(r1, C1, size=n)     # positions vraies de l'objet 1, (n, 3)
    p2 = rng.multivariate_normal(r2, C2, size=n)     # positions vraies de l'objet 2, (n, 3)
    r_rel = p2 - p1                                  # positions relatives, (n, 3)

    v_rel = np.asarray(v2, float) - np.asarray(v1, float)   # vitesse relative connue, (3,)

    miss = _miss_distance(r_rel, v_rel)              # distance minimale de chaque tirage, (n,)
    hits = np.count_nonzero(miss <= hard_body_radius)
    return _estimate(hits, n)


def pc_montecarlo_6d(r1, v1, P1, r2, v2, P2, hard_body_radius,
                     n=1_000_000, seed=None):
    """Monte Carlo avec incertitude sur la position ET sur la vitesse.

    Le mouvement relatif reste rectiligne, mais la vitesse relative change à
    chaque tirage : le plan de rencontre n'est donc plus le même d'un tirage
    à l'autre, et on n'utilise pas la projection de encounter.py.

    r1, v1, r2, v2 : (3,) positions (m) et vitesses (m/s) au TCA nominal
    P1, P2         : (6, 6) covariances d'état, ordre (x, y, z, vx, vy, vz)
    """
    rng = np.random.default_rng(seed)

    # état estimé de chaque objet, vecteur (6,) = position puis vitesse
    mean1 = np.concatenate([r1, v1])
    mean2 = np.concatenate([r2, v2])

    x1 = rng.multivariate_normal(mean1, P1, size=n)  # états vrais de l'objet 1, (n, 6)
    x2 = rng.multivariate_normal(mean2, P2, size=n)  # états vrais de l'objet 2, (n, 6)

    r_rel = x2[:, :3] - x1[:, :3]                    # colonnes 0 à 2 : positions relatives, (n, 3)
    v_rel = x2[:, 3:] - x1[:, 3:]                    # colonnes 3 à 5 : vitesses relatives, (n, 3)

    miss = _miss_distance(r_rel, v_rel)              # distance minimale de chaque tirage, (n,)
    hits = np.count_nonzero(miss <= hard_body_radius)
    return _estimate(hits, n)

# Traitement du cas où le les incertitudes ne sont pas gaussiennes
def _segment_min_distance(p0, p1):
    """Distance minimale entre l'origine (l'objet 1) et le segment [p0, p1], pour chaque tirage.

    p0, p1 : positions relatives au début et à la fin d'un petit pas, (n, 3)
    retour : distance minimale sur le segment, (n,)
    """
    d = p1 - p0                                   # déplacement relatif pendant le pas, (n, 3)
    dd = np.sum(d * d, axis=1)                    # |d|², (n,)
    # point du segment p0 + s·d le plus proche de l'origine : s = -(p0·d)/|d|²
    # (si d = 0, on évite la division par 0 et on prend s = 0)
    s = np.where(dd > 0, -np.sum(p0 * d, axis=1) / np.where(dd > 0, dd, 1.0), 0.0)   # (n,)
    s = np.clip(s, 0.0, 1.0)                      # on reste SUR le segment : 0 = début, 1 = fin, (n,)
    closest = p0 + d * s[:, None]                 # point le plus proche, (n, 3) ; s[:, None] est (n, 1)
    return np.linalg.norm(closest, axis=1)        # (n,)


def pc_montecarlo_propagated(x1, P1, x2, P2, duration, hard_body_radius, window,
                             n=100_000, seed=None, dt=10.0, dt_fine=0.5, use_j2=True):
    """Monte Carlo avec propagation NON LINÉAIRE de chaque tirage depuis t0.

    x1, x2   : états estimés à t0, (6,) [m, m/s]
    P1, P2   : covariances d'état à t0, (6, 6)
    duration : temps entre t0 et le TCA nominal (s)
    window   : demi-largeur de la fenêtre de recherche autour du TCA (s)
    dt       : pas RK4 jusqu'au début de la fenêtre (s)
    dt_fine  : pas RK4 dans la fenêtre (s)
    retour   : (Pc, erreur standard)
    """
    rng = np.random.default_rng(seed)
    s1 = rng.multivariate_normal(x1, P1, size=n)          # n états possibles de l'objet 1 à t0, (n, 6)
    s2 = rng.multivariate_normal(x2, P2, size=n)          # n états possibles de l'objet 2 à t0, (n, 6)

    # 1) propagation de tous les tirages jusqu'au début de la fenêtre (TCA - window)
    s1 = propagate(s1, duration - window, dt, use_j2)     # (n, 6)
    s2 = propagate(s2, duration - window, dt, use_j2)     # (n, 6)

    # 2) traversée de la fenêtre [TCA - window, TCA + window] à petits pas
    rel_prev = s2[:, :3] - s1[:, :3]                      # position relative au début, (n, 3)
    min_dist = np.linalg.norm(rel_prev, axis=1)           # plus petite distance vue jusqu'ici, (n,)
    n_steps = int(np.ceil(2 * window / dt_fine))          # nombre de petits pas
    h = 2 * window / n_steps                              # pas exact pour tomber pile sur TCA + window
    for _ in range(n_steps):
        s1 = rk4_step(s1, h, use_j2)                      # (n, 6)
        s2 = rk4_step(s2, h, use_j2)                      # (n, 6)
        rel = s2[:, :3] - s1[:, :3]                       # position relative à la fin du pas, (n, 3)
        min_dist = np.minimum(min_dist, _segment_min_distance(rel_prev, rel))   # (n,)
        rel_prev = rel

    # 3) comptage : collision si la distance minimale passe sous le rayon combiné
    hits = np.count_nonzero(min_dist <= hard_body_radius)
    return _estimate(hits, n)