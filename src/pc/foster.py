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


# ---------------------------------------------------------------------------
# Relâchement de H3 : Foster moyenné sur l'incertitude de vitesse
# ---------------------------------------------------------------------------

def _pc_disc_batch(miss_2d, cov_2d, hard_body_radius, n_r=30, n_theta=60):
    """Intégrale de la gaussienne 2D sur le disque, pour M cas à la fois.

    Même calcul que pc_foster_2d, mais vectorisé : quadrature de Gauss-Legendre
    en rayon et pas régulier en angle (précision ~1e-6 en relatif).
    miss_2d : (M, 2)   cov_2d : (M, 2, 2)   retour : (M,)
    """
    R = hard_body_radius
    g, w = np.polynomial.legendre.leggauss(n_r)                  # noeuds et poids sur [-1, 1], (n_r,)
    rho = (g + 1) * R / 2                                        # rayons dans [0, R], (n_r,)
    w_rho = w * R / 2 * rho                                      # poids radiaux (jacobien rho dr), (n_r,)
    theta = np.linspace(0, 2 * np.pi, n_theta, endpoint=False)   # (n_theta,)
    px = (rho[:, None] * np.cos(theta)).ravel()                  # points du disque, (n_r*n_theta,)
    py = (rho[:, None] * np.sin(theta)).ravel()
    wq = np.repeat(w_rho, n_theta) * (2 * np.pi / n_theta)       # poids de quadrature, (n_r*n_theta,)

    a, b, c = cov_2d[:, 0, 0], cov_2d[:, 0, 1], cov_2d[:, 1, 1]  # (M,) chacun
    det = a * c - b * b                                          # déterminant, (M,)
    dx = px[None, :] - miss_2d[:, :1]                            # (M, n_r*n_theta)
    dy = py[None, :] - miss_2d[:, 1:]
    maha = (c[:, None] * dx**2 - 2 * b[:, None] * dx * dy + a[:, None] * dy**2) / det[:, None]
    pdf = np.exp(-0.5 * maha) / (2 * np.pi * np.sqrt(det))[:, None]
    return pdf @ wq                                              # (M,)


def pc_foster_velocity_averaged(r1, v1, P1, r2, v2, P2, hard_body_radius,
                                n=20_000, seed=None):
    """Pc avec incertitude de vitesse : moyenne de Foster sur les vitesses possibles.

    Idée : si on connaissait la vraie vitesse relative v, la Pc serait exactement
    celle de Foster avec ce v (mouvement rectiligne, positions gaussiennes).
    On tire donc n vitesses relatives possibles et on moyenne les Pc de Foster :
        Pc = E_v[ Pc_Foster(v) ]
    Même résultat que pc_montecarlo_6d (positions et vitesses non corrélées),
    mais avec beaucoup moins de bruit, car on intègre la position exactement.

    r1, v1, r2, v2 : (3,) positions (m) et vitesses (m/s) au TCA nominal
    P1, P2         : (6, 6) covariances d'état ; seuls les blocs position (3, 3)
                     et vitesse (3, 3) sont utilisés (corrélations croisées ignorées)
    retour         : (Pc moyenne, erreur standard de la moyenne)
    """
    rng = np.random.default_rng(seed)
    r_rel = np.asarray(r2, float) - np.asarray(r1, float)                      # (3,)
    C_pos = P1[:3, :3] + P2[:3, :3]                                            # covariance de position relative, (3, 3)
    C_vel = P1[3:, 3:] + P2[3:, 3:]                                            # covariance de vitesse relative, (3, 3)
    v_mean = np.asarray(v2, float) - np.asarray(v1, float)                     # (3,)
    v_rel = rng.multivariate_normal(v_mean, C_vel, size=n)                     # n vitesses relatives possibles, (n, 3)

    # repère de rencontre de chaque tirage (mêmes conventions que encounter_frame)
    z = v_rel / np.linalg.norm(v_rel, axis=1, keepdims=True)                   # (n, 3)
    r_perp = r_rel[None, :] - (z @ r_rel)[:, None] * z                         # (n, 3)
    norm_perp = np.linalg.norm(r_perp, axis=1, keepdims=True)                  # (n, 1)
    ref = np.where(np.abs(z[:, :1]) < 0.9, [[1.0, 0.0, 0.0]], [[0.0, 1.0, 0.0]])   # secours si manque nul, (n, 3)
    ref = ref - np.sum(ref * z, axis=1, keepdims=True) * z
    x = np.where(norm_perp > 1e-6, r_perp / np.maximum(norm_perp, 1e-300),
                 ref / np.linalg.norm(ref, axis=1, keepdims=True))             # (n, 3)
    y = np.cross(z, x)                                                         # (n, 3)
    proj = np.stack([x, y], axis=1)                                            # projection 3D -> plan, (n, 2, 3)

    miss_2d = proj @ r_rel                                                     # (n, 2)
    cov_2d = proj @ C_pos @ proj.transpose(0, 2, 1)                            # (n, 2, 2)
    pcs = _pc_disc_batch(miss_2d, cov_2d, hard_body_radius)                    # Pc de Foster de chaque tirage, (n,)
    return float(pcs.mean()), float(pcs.std() / np.sqrt(n))
