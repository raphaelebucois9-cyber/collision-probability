# Probabilité de collision entre deux objets en orbite

Calcul de la probabilité de collision (Pc) entre un satellite et un débris par la méthode 2D de Foster & Estes, validé par simulation Monte Carlo.

## Principe

Au moment du plus grand rapprochement (TCA), on connaît pour chaque objet sa position, sa vitesse et la covariance de l'erreur sur sa position. Le calcul se fait en trois étapes :

1. **Plan de rencontre** : on se place dans le plan perpendiculaire à la vitesse relative.
2. **Projection** : la distance de manque et la somme des deux covariances sont projetées dans ce plan.
3. **Intégration** : Pc est l'intégrale de la gaussienne 2D obtenue sur le disque de rayon R = R1 + R2.

### Hypothèses

- Rencontre courte : le mouvement relatif est rectiligne autour du TCA.
- Les erreurs de position sont gaussiennes et décorrélées entre les deux objets.
- L'incertitude sur les vitesses est négligée.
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
    encounter.py    plan de rencontre et projection des covariances
    foster.py       intégration de la gaussienne sur le disque
    montecarlo.py   estimations Monte Carlo 2D et 3D
tests/              tests unitaires (pytest)
notebooks/          validation et figures
figures/            figures générées par le notebook
```

## Références

- J. L. Foster et H. S. Estes, *A parametric analysis of orbital debris collision probability and maneuver rate for space vehicles*, NASA JSC-25898, 1992.
- M. R. Akella et K. T. Alfriend, « Probability of collision between space objects », *Journal of Guidance, Control, and Dynamics*, vol. 23, n° 5, 2000.
- M. S. Balch, R. Martin et S. Ferson, « Satellite conjunction analysis and the false confidence theorem », *Proceedings of the Royal Society A*, vol. 475, 2019.
