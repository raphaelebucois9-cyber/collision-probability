"""Plan de rencontre (B-plane) et projection des covariances.

Hypothèses (Foster & Estes 1992, Akella & Alfriend 2000) :
- rencontre courte : mouvement relatif rectiligne autour du TCA ;
- erreurs de position gaussiennes, décorrélées entre les deux objets ;
- incertitude sur la vitesse négligée.
"""
import numpy as np


def encounter_frame(r1, v1, r2, v2):
    """Matrice 3x3 dont les lignes sont les axes (x, y, z) du repère de rencontre.

    z : direction de la vitesse relative ;
    x : direction de la distance de manque (composante de r_rel normale à z) ;
    y : complète le trièdre direct (y = z ^ x).
    Le plan de rencontre est le plan (x, y), perpendiculaire à la vitesse relative.
    """
    r_rel = np.asarray(r2, float) - np.asarray(r1, float)
    v_rel = np.asarray(v2, float) - np.asarray(v1, float)

    z = v_rel / np.linalg.norm(v_rel)
    r_perp = r_rel - np.dot(r_rel, z) * z        # on retire la composante le long de v_rel, (3,)
    if np.linalg.norm(r_perp) < 1e-6:            # distance de manque nulle : direction x indéfinie
        # on prend n'importe quel vecteur perpendiculaire à z (la Pc ne dépend pas de ce choix)
        ref = np.array([1.0, 0.0, 0.0]) if abs(z[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        r_perp = ref - np.dot(ref, z) * z
    x = r_perp / np.linalg.norm(r_perp)
    y = np.cross(z, x)
    return np.vstack([x, y, z])

def time_to_closest_approach(r1, v1, r2, v2):
    """Temps (s) jusqu'à la plus proche approche, en mouvement relatif rectiligne.

    On annule la dérivée de |r_rel + v_rel t|^2 : t* = -(r_rel . v_rel) / |v_rel|^2.
    t* > 0 : les objets se rapprochent encore ; t* < 0 : le minimum est déjà passé.
    r1, v1, r2, v2 : positions et vitesses des deux objets au même instant, (3,) chacune.
    """
    r_rel = np.asarray(r2, float) - np.asarray(r1, float)    # (3,)
    v_rel = np.asarray(v2, float) - np.asarray(v1, float)    # (3,)
    return -np.dot(r_rel, v_rel) / np.dot(v_rel, v_rel)  #t* = -(r_rel . v_rel) / |v_rel|^2.

def encounter_duration(r1, v1, C1, r2, v2, C2, k=6.0):
    """Durée (s) de la rencontre : temps pour traverser le nuage d'incertitude.

    On mesure l'incertitude combinée le long de la vitesse relative (sigma_z), puis
    on compte le temps pour parcourir ±k sigma_z à la vitesse relative :
        duree = 2 k sigma_z / |v_rel|
    Foster (mouvement rectiligne) n'est valable que si cette durée est petite
    devant la période orbitale.
    r1, v1, r2, v2 : états au TCA, (3,) chacun ; C1, C2 : covariances de position, (3, 3).
    """
    v_rel = np.asarray(v2, float) - np.asarray(v1, float)          # (3,)
    z = v_rel / np.linalg.norm(v_rel)                              # direction de v_rel, (3,)
    C_comb = np.asarray(C1, float) + np.asarray(C2, float)         # covariance combinée, (3, 3)
    sigma_z = np.sqrt(z @ C_comb @ z)                              # écart-type le long de v_rel (m)
    return 2.0 * k * sigma_z / np.linalg.norm(v_rel)


def project_to_encounter_plane(r1, v1, C1, r2, v2, C2):
    """Distance de manque 2D et covariance combinée 2x2 dans le plan de rencontre."""
    R = encounter_frame(r1, v1, r2, v2)
    P = R[:2, :]                                  # projection 3D -> plan (x, y)

    r_rel = np.asarray(r2, float) - np.asarray(r1, float)
    miss_2d = P @ r_rel                           # vaut (d, 0) par construction
    C_comb = np.asarray(C1, float) + np.asarray(C2, float)
    C_2d = P @ C_comb @ P.T
    return miss_2d, C_2d