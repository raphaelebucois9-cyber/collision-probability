"""Corps non sphériques : forme projetée dans le plan de rencontre (hypothèse H4)."""
import numpy as np
from scipy.spatial import ConvexHull


def box_vertices(dims):
    """8 sommets d'un parallélépipède centré, dans son repère propre. dims (3,) -> (8, 3)."""
    half = 0.5 * np.asarray(dims, float)                         # demi-arêtes, (3,)
    signs = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)])  # (8, 3)
    return signs * half


def rotation_matrix(axis, angle):
    """Rotation d'un angle (rad) autour d'un axe (Rodrigues), (3, 3)."""
    k = np.asarray(axis, float)
    k = k / np.linalg.norm(k)                                    # axe unitaire, (3,)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])   # produit vectoriel, (3, 3)
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * (K @ K)


def projected_silhouette(dims, attitude, R_enc):
    """Silhouette 2D dans le plan de rencontre.

    dims     : arêtes (lx, ly, lz), (3,)
    attitude : rotation repère propre -> repère inertiel, (3, 3)
    R_enc    : matrice de encounter_frame (lignes x, y, z), (3, 3)
    retour   : sommets de l'enveloppe convexe, anti-horaire, (m, 2)
    """
    v_inertial = box_vertices(dims) @ attitude.T                 # (8, 3)
    v_plane = (v_inertial @ R_enc.T)[:, :2]                      # on garde x, y (on écrase z), (8, 2)
    return v_plane[ConvexHull(v_plane).vertices]                 # (m, 2)


def minkowski_sum(poly_a, poly_b):
    """Somme de Minkowski de deux polygones convexes. (m, 2), (p, 2) -> (q, 2)."""
    sums = (poly_a[:, None, :] + poly_b[None, :, :]).reshape(-1, 2)   # tous les a + b, (m*p, 2)
    return sums[ConvexHull(sums).vertices]


def combined_hard_body(dims1, att1, dims2, att2, R_enc):
    """Polygone de collision S1 ⊕ (−S2) : contact quand r2 − r1 est dedans."""
    s1 = projected_silhouette(dims1, att1, R_enc)               # (m, 2)
    s2 = projected_silhouette(dims2, att2, R_enc)               # (p, 2)
    return minkowski_sum(s1, -s2)


def polygon_area(poly):
    """Aire d'un polygone (formule des lacets), m²."""
    x, y = poly[:, 0], poly[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))