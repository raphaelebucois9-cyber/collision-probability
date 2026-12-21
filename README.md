# Probabilité de collision entre deux objets en orbite

Calcul de la probabilité de collision (Pc) entre un satellite et un débris par la méthode 2D de Foster & Estes, validé par simulation Monte Carlo.

## Principe

Au moment du plus grand rapprochement (TCA), on connaît pour chaque objet sa position, sa vitesse et la covariance de l'erreur sur sa position. Le calcul se fait en trois étapes :

1. **Plan de rencontre** : on se place dans le plan perpendiculaire à la vitesse relative.
2. **Projection** : la distance de manque et la somme des deux covariances sont projetées dans ce plan.
3. **Intégration** : Pc est l'intégrale de la gaussienne 2D obtenue sur le disque de rayon R = R1 + R2.

### Hypothèses

- Rencontre courte : le mouvement relatif est rectiligne autour du TCA.
- Les erreurs de position sont gaussiennes et décorrélées entre les deux objets (la forme gaussienne après propagation est testée dans la section « Incertitude propagée dans le temps »).
- L'incertitude sur les vitesses est négligée (hypothèse relâchée dans la section « Incertitude sur les vitesses »).
- Les deux objets sont assimilés à des sphères (rayon combiné R).

![Plan de rencontre](figures/encounter_plane.png)

## Validation

L'intégrale de Foster est comparée à deux estimations Monte Carlo (1 000 000 tirages chacune) :

- **2D** : tirages dans le plan de rencontre, ce qui vérifie l'intégration ;
- **3D** : tirage des positions des deux objets sans passer par le plan de rencontre, ce qui vérifie aussi la projection.

Cas test : distance de manque de 141 m, R = 10 m.

| Méthode        | Pc (± erreur standard) |
|----------------|------------------------|
| Foster         | 1,011 × 10⁻³           |
| Monte Carlo 2D | (1,000 ± 0,032) × 10⁻³ |
| Monte Carlo 3D | (0,984 ± 0,031) × 10⁻³ |

Les trois résultats sont compatibles. La comparaison est répétée sur une plage de distances de manque (covariance 2D de 150 m × 60 m, R = 30 m) :

![Validation de Foster par Monte Carlo](figures/validation_foster_mc.png)

## Dilution de la probabilité

À distance de manque fixée, Pc ne varie pas de façon monotone avec l'incertitude. La figure reprend le cas test en multipliant tous les écarts-types par un même facteur.

![Dilution de la probabilité](figures/dilution.png)

- **Incertitude faible** : les positions sont bien connues et le disque de collision est loin de la distribution, donc Pc est petite.
- **Maximum** : Pc atteint 4,1 × 10⁻³ pour un facteur d'environ 0,32.
- **Zone de dilution** : au-delà, la distribution s'étale et Pc diminue, uniquement parce que les positions sont moins bien connues.

Une Pc faible ne signifie donc pas forcément que la rencontre est sûre : elle peut venir de données imprécises. Le cas test (facteur 1) est dans la zone de dilution : avec de meilleures mesures et la même distance de manque estimée, Pc pourrait être jusqu'à quatre fois plus élevée.

## Incertitude sur les vitesses

Foster suppose les vitesses parfaitement connues : toutes les trajectoires relatives possibles sont alors parallèles, et le problème se ramène à un seul plan. Pour relâcher cette hypothèse, un Monte Carlo « 6D » tire la position **et** la vitesse de chaque objet selon une covariance 6×6, puis calcule pour chaque tirage la distance minimale d'un mouvement relatif rectiligne. La vitesse relative change d'un tirage à l'autre, donc le plan de rencontre aussi.

![Erreurs tirées sur l'état](figures/state_errors.png)

On compare Pc (Monte Carlo 6D) à Pc (Foster) en faisant varier l'écart-type σv de la vitesse (le même sur chaque axe et pour les deux objets), pour deux rencontres. Écarts-types de position : (100, 300, 100) m, R = 60 m, 400 000 tirages par point.

![Effet de l'incertitude de vitesse](figures/velocity_uncertainty_ratio.png)

- **Rencontre rapide (v_rel = 10,6 km/s)** : le rapport reste égal à 1 (entre 0,99 et 1,01) jusqu'à σv = 100 m/s. L'hypothèse de Foster tient.
- **Rencontre lente (v_rel = 10 m/s)** : le rapport reste proche de 1 jusqu'à σv ≈ 1 m/s, puis atteint 1,20 à 3 m/s, 1,55 à 10 m/s et 1,64 à 100 m/s. Foster sous-estime alors Pc.

Ce qui compte est le rapport σv / v_rel. Quand il n'est plus petit, la direction de la vitesse relative devient incertaine, et une erreur de position le long de la trajectoire devient en partie un décalage latéral.

**Limites** : le mouvement reste rectiligne. À faible vitesse relative, la rencontre est longue et la courbure de l'orbite compte aussi ; ce point sera traité par propagation des orbites. Les valeurs réalistes de σv dépendent de la détermination d'orbite.

## Incertitude propagée dans le temps

En opérationnel, l'état et la covariance d'un objet sont connus à la date de la détermination d'orbite t0, puis propagés jusqu'au TCA. La chaîne classique propage la covariance **linéairement** avec la matrice de transition d'état Φ (P_TCA = Φ P₀ Φᵀ), puis applique Foster : l'incertitude reste une ellipse gaussienne. En réalité, la dynamique est non linéaire.

Pour le vérifier, un **Monte Carlo propagé** tire n états possibles de chaque objet à t0, propage chacun avec la vraie dynamique (gravité + J2, Runge-Kutta 4), puis cherche la distance minimale de chaque tirage autour du TCA. Aucune hypothèse gaussienne n'est faite au TCA. Les scénarios sont construits à partir de la rencontre voulue : les états sont fixés au TCA puis remontés dans le temps pour obtenir les états à t0.

Orbite circulaire à 7000 km, écarts-types à t0 : 100 m en position et 1 m/s en vitesse par axe.

![Nuage banane contre ellipse](figures/banana.png)

Après 48 h, le vrai nuage s'étale sur environ ±1500 km le long de l'orbite et suit sa courbure (« banane »), alors que la propagation linéaire donne une ellipse droite.

On compare ensuite Pc (Monte Carlo propagé) à Pc (Φ + Foster), avec R = 1000 m (rayon volontairement grand pour compter assez de collisions) et jusqu'à 200 000 tirages par point, ajustés pour viser environ 400 collisions.

![Rapport selon la durée de propagation](figures/ratio_vs_duree.png)

| Durée | Rapport, distance de manque 0 m | Rapport, distance de manque 2000 m |
|-------|---------------------------------|------------------------------------|
| 3 h   | 0,95 ± 0,05                     | 1,05 ± 0,05                        |
| 6 h   | 1,10 ± 0,05                     | 0,89 ± 0,05                        |
| 12 h  | 0,92 ± 0,05                     | 1,15 ± 0,25                        |
| 24 h  | 0,93 ± 0,05                     | 1,01 ± 0,11                        |

Dernier cas : le débris croise l'orbite du satellite s km **devant** sa position prévue, c'est-à-dire dans la partie courbée de la banane (24 h, 40 000 tirages). L'instant de plus proche approche est recalculé (t* = −(r·v)/|v|²).

| s      | Pc Foster | Pc Monte Carlo        | Collisions comptées | Rapport     |
|--------|-----------|-----------------------|---------------------|-------------|
| 0 km   | 1,56e-3   | (1,72 ± 0,21) × 10⁻³  | 69                  | 1,11 ± 0,13 |
| 250 km | 1,03e-3   | (1,20 ± 0,17) × 10⁻³  | 48                  | 1,17 ± 0,17 |
| 500 km | 2,97e-4   | (2,0 ± 0,7) × 10⁻⁴    | 8                   | 0,67 ± 0,24 |
| 750 km | 4,2e-5    | (2,5 ± 2,5) × 10⁻⁵    | 1                   | 0,60 ± 0,60 |

**Conclusions**

- Malgré une banane très marquée, Foster avec covariance linéarisée reste à environ 10 à 15 % du Monte Carlo jusqu'à 24 h, pour une rencontre centrée comme dans les queues.
- La Pc ne dépend que de la densité de probabilité dans un petit disque de rayon R. À cette échelle, et parce que Foster linéarise au vrai TCA (l'ellipse y est inclinée le long de l'orbite), l'approximation linéaire reste bonne.
- Quand le débris passe loin dans la banane (500 km et plus), trop peu de collisions sont comptées pour conclure. Avec des Pc faibles, il faut comparer les méthodes par leur **rapport**, et non par leur différence, et vérifier le nombre de collisions comptées.
- Un premier écart net (rapport d'environ 0,4, avec peu de collisions) a été observé vers 96 h de propagation.

**Limites** : une seule géométrie (orbites circulaires croisées à 90°) et un seul niveau d'incertitude. Exprimer l'incertitude en éléments orbitaux, où elle reste gaussienne plus longtemps (Junkins et al., 1996), serait une suite naturelle.

## Rencontres lentes (hypothèse H1)

Foster suppose un mouvement relatif **rectiligne** pendant la rencontre. Cela tient quand les objets se croisent à plusieurs km/s, mais pas quand la vitesse relative est de quelques dixièmes de m/s (objets co-localisés) : la trajectoire relative se courbe, et la durée de la rencontre n'est plus négligeable devant la période orbitale.

**Critère.** La durée de la rencontre est Δτ = 2kσ_z / |v_rel| (k = 6), où σ_z est l'écart-type de la position relative le long de v_rel. Rapportée à la période T, Δτ/T mesure l'angle dont les orbites tournent pendant la rencontre.

**Expérience** (`notebooks/04_rencontres_lentes.ipynb`). Pour 10 vitesses relatives de 7000 à 0,0075 m/s, avec σ_position = 100 m, σ_vitesse = 1 cm/s, un rayon de 50 m et 20 000 tirages, on compare à Foster :
- le Monte Carlo 6D (droite, vitesses incertaines) : isole l'effet de H3 ;
- le Monte Carlo propagé (Newton + J2, fenêtre ±min(Δτ/2, T)) : vraie courbure.

![Rapport Monte Carlo / Foster selon Δτ/T](figures/slow_encounter_ratio.png)

| v_rel (m/s) | Δτ/T | MC 6D / Foster | MC propagé / Foster |
|---|---|---|---|
| 7000 | 4e-5 | 0,99 | 1,00 ± 0,03 |
| 71 | 4e-3 | 0,97 | 1,07 ± 0,03 |
| 0,73 | 0,40 | 0,96 | 1,05 ± 0,03 |
| 0,16 | 1,8 | 0,97 | 1,19 ± 0,03 |
| 0,035 | 8,4 | 1,04 | 2,11 ± 0,04 |
| 0,0075 | 39 | 1,13 | 2,36 ± 0,05 |

**Conclusions**
- Le rapport franchit 1,10 vers **Δτ/T ≈ 0,7** (interpolation entre 0,4 et 1,8). Au-delà, Foster sous-estime la Pc, d'un facteur 2 à 2,4 pour les rencontres les plus lentes.
- Le Monte Carlo 6D reste proche de 1 : l'écart vient de la courbure de la trajectoire (H1), et non de l'incertitude sur les vitesses (H3).
- Un petit excès constant (≈ 1,06) apparaît dès les rencontres rapides : il dépasse le bruit statistique, et je ne l'ai pas expliqué.

**Limites** : le seuil de 10 % est un choix, avec seulement deux points entre 0,4 et 2 ; le rayon de 50 m est choisi pour avoir assez de collisions comptées, il est plus grand que le rayon réel de deux objets ; la fenêtre est plafonnée à ±1 orbite, donc pour les rencontres les plus lentes la Pc est cumulée sur cette fenêtre ; une seule géométrie.

## Forme des corps (hypothèse H4)

Foster remplace chaque objet par une sphère, donc, dans le plan de rencontre, par un disque de rayon R. **La sphère reste le choix par défaut** quand les dimensions ne sont pas connues : avec la sphère circonscrite (demi-diagonale), la Pc obtenue est un majorant. Cette étude chiffre ce que coûte ce choix pour un corps allongé.

**Modèle.** Chaque objet est un parallélépipède orienté. Dans le plan de rencontre, la collision a lieu quand la position relative tombe dans la somme de Minkowski des deux silhouettes projetées. On intègre la même gaussienne sur ce polygone au lieu du disque (`pc_foster_polygon`).

**Expérience** (`notebooks/05_forme_des_corps.ipynb`). Satellite de 2 × 2 × 12 m, débris cubique de 1 m, σ = 20 m. On incline l'axe long de 0° à 90° par rapport à la direction de la vitesse relative, et on compare la Pc de la sphère circonscrite (R = 7,0 m) à la Pc exacte du polygone.

![Surestimation de la sphère circonscrite](figures/shape_orientation.png)

**Conclusions**
- La sphère circonscrite surestime la Pc d'un facteur **3,9 (satellite de côté, le meilleur cas) à 17 (satellite vu de bout)**, jusqu'à 19 à 3σ.
- Le rapport dépend peu de la distance de manque (0, 1σ et 3σ donnent des courbes quasi confondues) : quand σ est grand devant le corps, la Pc est proportionnelle à l'aire de l'ombre, et le rapport est à peu près aire de la sphère / aire de l'ombre.
- Si les dimensions sont connues, le polygone donne la Pc exacte pour une orientation donnée.
- Un disque de même aire n'est pas un substitut sûr : il est correct à 1 % quand σ est grand devant le corps, mais il sous-estime en queue de distribution (jusqu'à 11 % à 3σ).

**Limites** : formes convexes uniquement (parallélépipèdes) ; l'orientation est supposée connue, ce qui n'est pas le cas en pratique (une suite naturelle serait de prendre le maximum sur les orientations) ; une seule valeur de σ et un seul satellite.

## Installation

Testé sous Windows avec Python 3.14.

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

## Utilisation

Lancer les tests :

```powershell
pytest
```

Le notebook [notebooks/pc_validation.ipynb](notebooks/pc_validation.ipynb) reproduit les résultats et les figures ci-dessus.
Le notebook [notebooks/02_incertitude_vitesse.ipynb](notebooks/02_incertitude_vitesse.ipynb) reproduit l'étude sur l'incertitude des vitesses.
Le notebook [notebooks/04_rencontres_lentes.ipynb](notebooks/04_rencontres_lentes.ipynb) reproduit l'étude sur les rencontres lentes (environ 5 min).
Le notebook [notebooks/05_forme_des_corps.ipynb](notebooks/05_forme_des_corps.ipynb) reproduit l'étude sur la forme des corps (quelques secondes).
Le notebook [notebooks/03_propagation_banane.ipynb](notebooks/03_propagation_banane.ipynb) reproduit l'étude sur l'incertitude propagée (calculs longs : environ 1 h avec 200 000 tirages).

Exemple d'appel, depuis le dossier `src` (unités : m, m/s, m²) :

```python
import numpy as np
from pc.foster import pc_foster

r1 = np.array([7000e3, 0.0, 0.0]);   v1 = np.array([0.0, 7.5e3, 0.0])    # satellite
r2 = np.array([7000e3, 0.0, 200.0]); v2 = np.array([0.0, 0.0, 7.5e3])    # débris
C = np.diag([100.0**2, 300.0**2, 100.0**2])                              # covariance de position

print(pc_foster(r1, v1, C, r2, v2, C, hard_body_radius=10.0))            # environ 1,01e-3
```

## Structure

```
src/pc/
    encounter.py    plan de rencontre, projection des covariances, instant de plus proche approche, durée de rencontre
    foster.py       intégration de la gaussienne sur le disque ou sur un polygone, version avec covariance propagée
    montecarlo.py   estimations Monte Carlo 2D, 3D, 6D et propagée
    shapes.py       silhouettes de parallélépipèdes, somme de Minkowski (corps non sphériques)
    propagation.py  dynamique orbitale (gravité + J2), Runge-Kutta 4, matrice de transition Φ
tests/              tests unitaires (pytest)
notebooks/          validation et figures
figures/            figures générées par les notebooks
```

## Références

- J. L. Foster et H. S. Estes, *A parametric analysis of orbital debris collision probability and maneuver rate for space vehicles*, NASA JSC-25898, 1992.
- M. R. Akella et K. T. Alfriend, « Probability of collision between space objects », *Journal of Guidance, Control, and Dynamics*, vol. 23, n° 5, 2000.
- M. S. Balch, R. Martin et S. Ferson, « Satellite conjunction analysis and the false confidence theorem », *Proceedings of the Royal Society A*, vol. 475, 2019.
- V. T. Coppola, « Including Velocity Uncertainty in the Probability of Collision Between Space Objects », AAS 12-247, 2012.
- V. T. Coppola, « Evaluating the Short Encounter Assumption of the Probability of Collision Formula », AAS 12-248, 2012.
- J. L. Junkins, M. R. Akella et K. T. Alfriend, « Non-Gaussian error propagation in orbital mechanics », *Journal of the Astronautical Sciences*, vol. 44, n° 4, 1996.
