# Limites de la méthode de Foster pour la probabilité de collision

Ce projet reprend le calcul classique de la **probabilité de collision (Pc)** entre un satellite et un débris, la méthode 2D de Foster & Estes (1992), et cherche **à partir de quand ses hypothèses cessent d'être valables**.

La démarche :

1. coder la méthode de Foster et la **valider** par simulation Monte Carlo ;
2. **relâcher ses quatre hypothèses une par une** (H1 à H4), en comparant à chaque fois Foster à une référence Monte Carlo qui n'utilise pas l'hypothèse testée ;
3. en déduire, pour chaque hypothèse, **la valeur à partir de laquelle Foster ne tient plus**, et pourquoi ;
4. construire soi-même la covariance d'entrée par un **filtre de Kalman étendu** (détermination d'orbite à partir de mesures radar), au lieu de la supposer donnée.

## Résumé des résultats

| Hypothèse de Foster | Ce qu'on teste | Limite trouvée |
|---|---|---|
| **H1** Mouvement relatif rectiligne | rencontres lentes, durée de rencontre Δτ comparée à la période T | Foster tient tant que **Δτ/T ≲ 1,2** (rencontre d'environ une orbite) ; au-delà il sous-estime la Pc (×1,13 à Δτ/T = 1,6 ; ×1,2 à 1,8 ; ×2,4 à 39) |
| **H2** Incertitude gaussienne et figée | covariance propagée linéairement contre nuage propagé (« banane ») | écart ≤ 10 à 15 % **jusqu'à 24 h** de propagation, même avec une banane très marquée ; premier écart net vers 96 h |
| **H3** Vitesses sans incertitude | Monte Carlo 6D (position et vitesse tirées) | Foster tient tant que **(σv / v_rel) · (L / σ⊥) < 0,3**, où L est la distance de manque ou l'incertitude le long de v_rel ; au-delà, il peut sous-estimer (jusqu'à ×10 à d = 3σ) **ou surestimer** la Pc (×0,66 avec une incertitude allongée) |
| **H4** Objets sphériques | parallélépipède projeté contre sphère circonscrite | la sphère reste un majorant sûr, mais **surestime la Pc de ×3,9 à ×17** pour un satellite de 2 × 2 × 12 m |
| Étape 2 : covariance | filtre de Kalman étendu sur un passage radar simulé | covariance cohérente (NEES = 5,6 pour 6 attendu) et **très anisotrope** (35 / 22 / 95 m), loin d'un σ identique sur les trois axes |

## 1. Le problème et la méthode de Foster

Au moment du plus grand rapprochement (TCA), on connaît pour chaque objet une position estimée $\mathbf{r}_i$, une vitesse $\mathbf{v}_i$ et une covariance de position $C_i$. Il y a collision si la distance minimale entre les deux centres est inférieure au rayon combiné $R = R_1 + R_2$ :

$$d_{\min} = \min_t \lVert \mathbf{r}_2(t) - \mathbf{r}_1(t) \rVert < R$$

**Plan de rencontre.** On se place dans le plan perpendiculaire à la vitesse relative :

$$\mathbf{z} = \frac{\mathbf{v}_{\mathrm{rel}}}{\lVert \mathbf{v}_{\mathrm{rel}} \rVert}, \qquad \mathbf{x} = \frac{\mathbf{r}_\perp}{\lVert \mathbf{r}_\perp \rVert}, \qquad \mathbf{y} = \mathbf{z} \times \mathbf{x}$$

Avec $P$ les deux premières lignes de cette rotation, la distance de manque et la covariance combinée (erreurs des deux objets indépendantes) sont projetées en 2D :

$$\boldsymbol{\mu} = P\,(\mathbf{r}_2 - \mathbf{r}_1), \qquad C_{2D} = P\,(C_1 + C_2)\,P^{T}$$

**Formule de Foster.** La Pc est l'intégrale de la gaussienne 2D sur le disque de rayon $R$ :

$$P_c = \iint_{x^2 + y^2 \le R^2} \frac{1}{2\pi\sqrt{\det C_{2D}}} \exp\left[-\frac{1}{2}(\boldsymbol{\xi} - \boldsymbol{\mu})^{T} C_{2D}^{-1} (\boldsymbol{\xi} - \boldsymbol{\mu})\right] dx\,dy$$

![Plan de rencontre](figures/encounter_plane.png)

**Les quatre hypothèses** qui rendent ce calcul possible, et que le projet remet en question :

- **H1** : le mouvement relatif est **rectiligne uniforme** pendant la rencontre (rencontre courte) ;
- **H2** : les incertitudes sont **gaussiennes et figées** (la covariance au TCA est une ellipse qui ne change pas) ;
- **H3** : les **vitesses sont exactes**, seules les positions sont incertaines ;
- **H4** : les objets sont **sphériques**.

## 2. Validation par Monte Carlo

Le Monte Carlo sert de référence dans tout le projet. On tire $n$ scénarios possibles et on compte les collisions ; l'erreur standard est celle d'une loi binomiale :

$$\hat{P}_c = \frac{1}{n}\sum_{i=1}^{n} \mathbf{1}\left[d_{\min}^{(i)} \le R\right], \qquad \mathrm{SE} = \sqrt{\frac{\hat{P}_c\,(1 - \hat{P}_c)}{n}}$$

Cas test : distance de manque de 141 m, R = 10 m, 1 000 000 tirages. Le Monte Carlo 2D tire dans le plan de rencontre (vérifie l'intégration), le 3D tire les positions sans passer par le plan (vérifie aussi la projection).

| Méthode | Pc (± erreur standard) |
|---|---|
| Foster | 1,011 × 10⁻³ |
| Monte Carlo 2D | (1,000 ± 0,032) × 10⁻³ |
| Monte Carlo 3D | (0,984 ± 0,031) × 10⁻³ |

![Validation de Foster par Monte Carlo](figures/validation_foster_mc.png)

### Dilution de la probabilité

À distance de manque fixée, la Pc n'augmente pas toujours avec l'incertitude. Dans le cas isotrope ($\sigma$ identique sur les deux axes, distance de manque $d$), elle passe par un maximum :

$$P_{c,\max} \approx \frac{R^2}{e\,d^2} \quad \text{pour} \quad \sigma = \frac{d}{\sqrt{2}}$$

Au-delà, la Pc diminue uniquement parce que les positions sont moins bien connues. Une Pc faible ne signifie donc pas forcément que la rencontre est sûre. Sur le cas test, le maximum (4,1 × 10⁻³) est atteint pour un facteur d'échelle d'environ 0,32 sur les écarts-types : le cas test est dans la zone de dilution.

![Dilution de la probabilité](figures/dilution.png)

## 3. H1 : mouvement relatif rectiligne (rencontres lentes)

Foster suppose que la rencontre est assez courte pour que la trajectoire relative soit une droite. C'est vrai quand les objets se croisent à plusieurs km/s, pas quand la vitesse relative est de quelques dixièmes de m/s (objets co-localisés).

**Critère.** La durée de la rencontre est le temps mis pour traverser le nuage d'incertitude le long de la vitesse relative. On prend la largeur du nuage égale à ±k écarts-types (k = 6, ce qui contient pratiquement toute la probabilité). L'angle θ dont les orbites tournent pendant ce temps mesure la courbure :

$$\Delta\tau = \frac{2\,k\,\sigma_z}{\lVert \mathbf{v}_{\mathrm{rel}} \rVert}, \qquad \sigma_z = \sqrt{\mathbf{z}^{T} (C_1 + C_2)\,\mathbf{z}}, \qquad \theta = 2\pi\,\frac{\Delta\tau}{T}$$

**Expérience** ([notebook 04](notebooks/04_rencontres_lentes.ipynb)). Pour 19 vitesses relatives de 7000 à 0,0075 m/s, dont 9 resserrées entre Δτ/T = 0,5 et 1,6 pour localiser le seuil (σ position 100 m, σ vitesse 1 cm/s, R = 50 m, 20 000 tirages), on compare à Foster :

- le **Monte Carlo 6D** (droite, vitesses incertaines) : isole l'effet de H3 ;
- le **Monte Carlo propagé** (chaque tirage suit la vraie dynamique, Newton + J2, sur une fenêtre de ±min(Δτ/2, T) autour du TCA) : la vraie courbure.

![Rapport Monte Carlo / Foster selon Δτ/T](figures/slow_encounter_ratio.png)

| v_rel (m/s) | Δτ/T | MC 6D / Foster | MC propagé / Foster |
|---|---|---|---|
| 7000 | 4·10⁻⁵ | 0,99 | 1,00 ± 0,03 |
| 71 | 4·10⁻³ | 0,97 | 1,07 ± 0,03 |
| 0,73 | 0,40 | 0,96 | 1,05 ± 0,03 |
| 0,58 | 0,50 | 0,96 | 1,05 ± 0,03 |
| 0,42 | 0,70 | 0,97 | 1,03 ± 0,03 |
| 0,32 | 0,90 | 0,96 | 1,07 ± 0,03 |
| 0,29 | 1,0 | 0,96 | 1,09 ± 0,03 |
| 0,24 | 1,2 | 0,96 | 1,10 ± 0,03 |
| 0,21 | 1,4 | 0,96 | 1,12 ± 0,03 |
| 0,18 | 1,6 | 0,96 | 1,13 ± 0,03 |
| 0,16 | 1,8 | 0,97 | 1,19 ± 0,03 |
| 0,035 | 8,4 | 1,04 | 2,11 ± 0,04 |
| 0,0075 | 39 | 1,13 | 2,36 ± 0,05 |

**Conclusions**

- Le rapport reste entre 1,03 et 1,07 jusqu'à Δτ/T = 0,9, puis monte régulièrement et franchit 1,10 vers **Δτ/T ≈ 1,2**. Au-delà, Foster sous-estime la Pc, jusqu'à un facteur 2,4.
- Foster tient plus longtemps qu'on ne l'attendrait (une rencontre « d'une orbite entière ») parce que Δτ est compté sur ±6σ. L'essentiel de la probabilité est dans ±2σ, donc la partie utile de la rencontre dure environ Δτ/3 : à Δτ/T = 1,2, elle ne couvre qu'environ 0,4 orbite.
- Le Monte Carlo 6D reste proche de 1 : l'écart vient de la **courbure de la trajectoire** (H1), pas de l'incertitude sur les vitesses (H3).

**Pourquoi la ligne droite ne suffit plus.** Pour une rencontre lente (v_rel = 0,16 m/s, Δτ/T = 1,8), on suit chaque scénario du Monte Carlo au cours du temps, en ligne droite (hypothèse de Foster) et avec la vraie dynamique. Un scénario est un tirage dans l'incertitude, c'est-à-dire une réalité possible ; la Pc est la proportion de scénarios qui touchent.

![Distance débris-satellite : ligne droite contre vraie trajectoire](figures/slow_encounter_trajectories.png)

- En ligne droite, la distance passe par **un seul minimum** (le TCA) puis augmente indéfiniment : une seule chance de collision.
- En réalité, la distance **oscille entre environ 50 et 300 m** pendant toute l'orbite : le mouvement relatif est une courbe qui ramène le débris près du satellite, d'où plusieurs chances de collision.
- Sur 6 000 scénarios, 237 touchent dans les deux cas, **94 ne touchent qu'en réalité** (le débris revient une demi-orbite plus tard) et **60 ne touchent qu'en ligne droite** (la vraie trajectoire se courbe et passe à côté). Bilan : +34 collisions, soit un rapport de 1,11. À Δτ/T = 8,4, le bilan est de 440 gagnés pour 115 perdus (rapport ≈ 2,2).
- La limite de H1 vient donc des **passages répétés** près du satellite, que la formule de Foster ne peut pas voir puisqu'elle ne considère qu'une traversée.
- Pour une rencontre lente, chaque scénario a son propre instant de plus proche approche, $t^* = -\dfrac{\mathbf{r}_{\mathrm{rel}} \cdot \mathbf{v}_{\mathrm{rel}}}{\lVert \mathbf{v}_{\mathrm{rel}} \rVert^2}$, qui peut être décalé de plusieurs centaines de secondes : la droite tangente au TCA s'écarte alors de la vraie trajectoire.

**Limites** : seuil de 10 % choisi ; l'erreur statistique (±0,03) rend le seuil précis à environ ±0,2 en Δτ/T ; R = 50 m (plus grand que la réalité, pour compter assez de collisions) ; fenêtre plafonnée à ±1 orbite ; une seule géométrie. Un léger excès constant (≈ 1,06) apparaît dès les rencontres rapides, au-delà du bruit statistique ; il n'est pas expliqué à ce stade.

## 4. H2 : incertitude gaussienne et figée (propagation)

En opérationnel, l'état et la covariance sont connus à la date de la détermination d'orbite $t_0$, puis propagés jusqu'au TCA. La dynamique utilisée est la gravité terrestre avec l'aplatissement $J_2$, intégrée par Runge-Kutta 4 :

$$\dot{\mathbf{r}} = \mathbf{v}, \qquad \dot{\mathbf{v}} = -\frac{\mu\,\mathbf{r}}{\lVert \mathbf{r} \rVert^3} + \mathbf{a}_{J_2}(\mathbf{r})$$

La chaîne classique propage la covariance **linéairement** avec la matrice de transition d'état $\Phi$ (calculée par différences finies), puis applique Foster :

$$\delta\mathbf{x}(t) = \Phi\,\delta\mathbf{x}_0, \qquad P_{\mathrm{TCA}} = \Phi\,P_0\,\Phi^{T}$$

L'incertitude reste alors une ellipse. Le **Monte Carlo propagé** tire $n$ états à $t_0$, propage chacun avec la vraie dynamique, et cherche la distance minimale de chaque tirage autour du TCA, sans aucune hypothèse gaussienne.

**Expérience** ([notebook 03](notebooks/03_propagation_banane.ipynb)). Orbite circulaire à 7000 km, écarts-types à $t_0$ de 100 m et 1 m/s par axe.

![Nuage d'incertitude : gaussienne (ellipses) contre vraie dynamique](figures/banana.png)

Chaque point bleu est une position possible du satellite à un instant donné (une photo du nuage d'incertitude, pas une trajectoire), relative à sa position prévue en (0, 0). Les ellipses rouges sont celles de la gaussienne propagée avec Φ.

1. **À t0**, la détermination d'orbite donne une incertitude gaussienne de 100 m par axe. En 2D, une gaussienne est un nuage dont les zones de même probabilité sont des **ellipses** (1σ : 39 %, 2σ : 86 %, 3σ : 99 % des positions), ici des cercles. Propager linéairement ($P = \Phi P_0 \Phi^T$) donne toujours une ellipse.
2. **Après 3 h**, le vrai nuage (σ ≈ 36 km le long de l'orbite, 1 km en radial) tient dans les ellipses de Φ : l'hypothèse est bonne.
3. **Après 48 h**, le vrai nuage s'étale sur environ ±1500 km le long de l'orbite. Tous les satellites possibles restent sur la même orbite, simplement en avance ou en retard : le nuage prend la forme de l'arc de l'orbite (« banane »), qui descend jusqu'à 280 km sous la tangente. L'ellipse de Φ, elle, reste sur la tangente : elle met de la probabilité là où il n'y a aucun satellite et presque rien aux bouts de la banane.

La question est donc : cette erreur de forme fausse-t-elle la Pc ?

![Rapport selon la durée de propagation](figures/ratio_vs_duree.png)

| Durée | Rapport MC / Foster, manque 0 m | Rapport MC / Foster, manque 2000 m |
|---|---|---|
| 3 h | 0,95 ± 0,05 | 1,05 ± 0,05 |
| 6 h | 1,10 ± 0,05 | 0,89 ± 0,05 |
| 12 h | 0,92 ± 0,05 | 1,15 ± 0,25 |
| 24 h | 0,93 ± 0,05 | 1,01 ± 0,11 |

R = 1000 m (volontairement grand) et jusqu'à 200 000 tirages par point. Dernier cas : le débris croise l'orbite s km **devant** la position prévue du satellite, dans la partie courbée de la banane (24 h, 40 000 tirages).

| s | Pc Foster | Pc Monte Carlo | Collisions comptées | Rapport |
|---|---|---|---|---|
| 0 km | 1,56·10⁻³ | (1,72 ± 0,21)·10⁻³ | 69 | 1,11 ± 0,13 |
| 250 km | 1,03·10⁻³ | (1,20 ± 0,17)·10⁻³ | 48 | 1,17 ± 0,17 |
| 500 km | 2,97·10⁻⁴ | (2,0 ± 0,7)·10⁻⁴ | 8 | 0,67 ± 0,24 |
| 750 km | 4,2·10⁻⁵ | (2,5 ± 2,5)·10⁻⁵ | 1 | 0,60 ± 0,60 |

**Conclusions**

- Malgré une banane très marquée, Foster avec covariance linéarisée reste à **10 à 15 %** du Monte Carlo jusqu'à 24 h, pour une rencontre centrée comme dans les queues.
- Raison : la Pc ne dépend que de la densité dans un petit disque de rayon R, et Foster linéarise au vrai TCA, où l'ellipse est inclinée le long de l'orbite.
- À 500 km et plus dans la banane, trop peu de collisions sont comptées pour conclure. Quand la Pc est faible, on compare les méthodes par leur **rapport**, et on vérifie le nombre de collisions.
- Un premier écart net (rapport ≈ 0,4, avec peu de collisions) apparaît vers 96 h.

**Limites** : une seule géométrie et un seul niveau d'incertitude. Exprimer l'incertitude en éléments orbitaux, où elle reste gaussienne plus longtemps (Junkins et al., 1996), serait une suite naturelle.

## 5. H3 : vitesses sans incertitude

Si les vitesses sont exactes, toutes les trajectoires relatives possibles sont parallèles et le problème se ramène à un seul plan. Le **Monte Carlo 6D** tire la position **et** la vitesse de chaque objet :

$$\mathbf{x}_i^{(k)} \sim \mathcal{N}(\hat{\mathbf{x}}_i, P_i), \qquad P_i = \mathrm{diag}\left(\sigma_r^2 I_3,\ \sigma_v^2 I_3\right)$$

Chaque tirage a sa propre vitesse relative, donc son propre plan de rencontre.

**Expérience** ([notebook 02](notebooks/02_incertitude_vitesse.ipynb)). σ de position (100, 300, 100) m, R = 60 m, 400 000 tirages par point, σv variable.

![Erreurs tirées sur l'état](figures/state_errors.png)

![Effet de l'incertitude de vitesse](figures/velocity_uncertainty_ratio.png)

**Conclusions**

- **Rencontre rapide (v_rel = 10,6 km/s)** : rapport entre 0,99 et 1,01 jusqu'à σv = 100 m/s. H3 tient.
- **Rencontre lente (v_rel = 10 m/s)** : rapport proche de 1 jusqu'à σv ≈ 1 m/s, puis 1,20 à 3 m/s, 1,55 à 10 m/s et 1,64 à 100 m/s. Foster sous-estime la Pc.
- Ce qui compte est le rapport **σv / v_rel** : quand il n'est plus petit, la direction de la vitesse relative devient incertaine, et une erreur de position le long de la trajectoire devient en partie un décalage latéral.

### Étude approfondie : une limite chiffrée pour H3

Deux vitesses relatives ne suffisent pas à donner une limite. On reprend l'étude sur une rencontre « canonique » (objet 2 à une distance de manque $d$ selon $x$, vitesse relative selon $z$, 100 m par axe et par objet, soit $\sigma = 141$ m combiné, R = 60 m), en avançant étape par étape ([notebook 02](notebooks/02_incertitude_vitesse.ipynb), cellules 5 à 9).

**Étape 1 : une seule loi pour toutes les vitesses.** Pour 7 vitesses relatives de 1 m/s à 10 km/s, les courbes se superposent exactement quand on trace le rapport en fonction de $\sigma_v / v_{\mathrm{rel}}$. Ce n'est pas un hasard : en ligne droite, la distance minimale ne dépend que de la **direction** de $\mathbf{v}_{\mathrm{rel}}$, et cette direction ne dépend que de $\sigma_v / v_{\mathrm{rel}}$. Avec $d \approx \sigma$, le rapport dépasse 1,10 vers $\sigma_v / v_{\mathrm{rel}} \approx 0{,}3$ et plafonne à 1,2.

![Une seule courbe pour toutes les vitesses relatives](figures/h3_collapse.png)

**Étape 2 : seule l'erreur de vitesse vers la distance de manque compte.** On met l'incertitude de vitesse sur un seul axe. Selon $z$ (le long de $\mathbf{v}_{\mathrm{rel}}$), elle change la norme mais pas la direction : aucun effet. Selon $y$, le plan de rencontre tourne autour de $x$ : aucun effet avec des positions isotropes. Selon $x$, la trajectoire s'incline d'un angle $\theta$ vers l'objet 1 et la distance de manque projetée diminue :

$$d' = d\cos\theta, \qquad \theta \approx \frac{\sqrt{2}\,\sigma_v}{v_{\mathrm{rel}}}$$

![Effet de chaque composante de l'erreur de vitesse](figures/h3_axes.png)

**Étape 3 : l'effet dépend de la distance de manque.** Chaque courbe correspond à une rencontre de distance de manque $d$ fixée (celle du CDM). Quand la vitesse relative est mal connue, la trajectoire peut être inclinée vers l'objet 1, et la distance de manque vue dans le plan de rencontre devient $d\cos\theta$, donc plus petite. L'effet est nul si $d = 0$ : le débris vise déjà le centre, l'incliner ne le rapproche pas. Il grandit avec $d$, car le débris passe alors dans la queue de la gaussienne, où la densité de probabilité varie très vite : se rapprocher un peu la multiplie beaucoup. Par exemple, une inclinaison de 30° multiplie la Pc par 1,13 pour $d = \sigma$, mais par 3,1 pour $d = 3\sigma$. Quand $\sigma_v$ dépasse $v_{\mathrm{rel}}$, toutes les directions deviennent possibles et le rapport plafonne : 1,0 pour $d = 0$, 1,2 pour $d = \sigma$, 2,3 pour $d = 2\sigma$ et **10 pour $d = 3\sigma$**.

Les points sont le Monte Carlo 6D. Les traits sont une nouvelle méthode, le **Foster moyenné sur les vitesses**. Elle part d'un constat simple : si l'on connaissait la vraie vitesse relative, Foster serait exact. Comme on ne connaît que sa valeur estimée et son incertitude (fournies par le CDM), on tire des vitesses relatives possibles selon cette incertitude, on calcule Foster pour chacune, puis on fait la moyenne :

$$P_c = \mathbb{E}_{\mathbf{v}}\left[\,P_c^{\mathrm{Foster}}(\mathbf{v})\,\right]$$

Les deux méthodes donnent le même résultat, mais le Foster moyenné est beaucoup moins bruité : le Monte Carlo tire aussi la position et compte des collisions (0 ou 1 par tirage), alors que le Foster moyenné ne tire que la vitesse et calcule la partie position exactement, par l'intégrale de Foster. Il est codé dans `pc_foster_velocity_averaged` (`foster.py`).

![Effet selon la distance de manque](figures/h3_distance.png)

**Étape 4 : un critère simple.** Pour de petits angles, la Pc est multipliée en moyenne par

$$\mathbb{E}\left[e^{\,d^2\theta^2 / (2\sigma^2)}\right] = \left(1 - 2\,\frac{d^2}{\sigma^2}\,\frac{\sigma_v^2}{v_{\mathrm{rel}}^2}\right)^{-1/2}$$

qui dépasse 1,10 quand $(\sigma_v / v_{\mathrm{rel}}) \cdot (d/\sigma) \approx 0{,}3$. Les seuils mesurés le confirment : 0,30 à 0,32 pour $d/\sigma$ de 1,5 à 5. Un second effet suit la même loi : une grande incertitude $\sigma_\parallel$ le long de $\mathbf{v}_{\mathrm{rel}}$, inclinée de $\theta$, déborde dans le plan de rencontre de $\sigma_\parallel \theta$ (seuils 0,27 à 0,31 pour $\sigma_\parallel / \sigma_\perp$ de 2 à 30). D'où le critère :

$$\boxed{\;\frac{\sigma_v}{v_{\mathrm{rel}}} \cdot \frac{L}{\sigma_\perp} < 0{,}3, \qquad L = \max(d,\ \sigma_\parallel)\;}$$

![Seuil de validité de H3](figures/h3_criterion.png)

**Étape 5 : Foster peut aussi surestimer.** Avec une incertitude allongée le long de $\mathbf{v}_{\mathrm{rel}}$ ($\sigma_\parallel$ = 1000 m), l'inclinaison étale le nuage dans le plan (dilution) : à $\sigma_v / v_{\mathrm{rel}} = 0{,}1$, le rapport vaut **0,66** pour $d$ = 150 m, mais **3,8** pour $d$ = 424 m. Le sens de l'erreur dépend de la géométrie ; seul le critère ci-dessus dit quand on peut faire confiance à Foster.

![Sous-estimation ou surestimation selon la géométrie](figures/h3_anisotropic.png)

**Limites** : mouvement rectiligne (H1 supposée vraie), positions et vitesses non corrélées, seuil de 10 % choisi ; le critère est obtenu par une approximation aux petits angles, vérifiée numériquement.

## 6. H4 : objets sphériques

Foster remplace chaque objet par une sphère, donc par un disque dans le plan de rencontre. **La sphère reste le choix par défaut** quand les dimensions ne sont pas connues : avec la sphère circonscrite (rayon = demi-diagonale), la Pc obtenue est un majorant. Cette étude chiffre ce que coûte ce choix.

**Modèle.** Chaque objet est un parallélépipède orienté. Sa silhouette $S_i$ est l'enveloppe convexe de ses sommets projetés dans le plan de rencontre. Il y a contact quand la position relative tombe dans la somme de Minkowski des deux silhouettes, sur laquelle on intègre la même gaussienne :

$$S = S_1 \oplus (-S_2) = \{\mathbf{a} - \mathbf{b} : \mathbf{a} \in S_1,\ \mathbf{b} \in S_2\}, \qquad P_c = \iint_{S} \mathcal{N}(\boldsymbol{\xi};\, \boldsymbol{\mu}, C_{2D})\, d\boldsymbol{\xi}$$

**Expérience** ([notebook 05](notebooks/05_forme_des_corps.ipynb)). Satellite de 2 × 2 × 12 m, débris cubique de 1 m, σ = 20 m. On incline l'axe long de 0° (vu de bout) à 90° (vu de côté) et on compare la sphère circonscrite (R = 7,0 m, 155 m²) au polygone exact.

**Que représente l'angle ?** C'est l'orientation du grand axe du satellite par rapport à la direction d'arrivée du débris. À 0°, le débris voit le satellite **par le bout**, comme un crayon regardé par la pointe : son ombre ne fait que 3 × 3 = 9 m². À 90°, il le voit **de côté** : l'ombre fait 3 × 13 = 39 m². Le disque de la sphère, lui, fait toujours 155 m², quel que soit l'angle.

![Ce que représente l'angle](figures/h4_angle.png)

Comme σ = 20 m est grand devant ces tailles, la gaussienne est presque plate sur l'ombre : la Pc est proportionnelle à l'aire, et le rapport des Pc est le rapport des aires (155 / 9 ≈ 17 à 0°, 155 / 39 ≈ 4 à 90°). C'est pour cela que les courbes à 0σ, 1σ et 3σ se superposent presque : la distance de manque change beaucoup la valeur de la Pc elle-même, mais presque pas le **rapport** sphère / polygone.

![Surestimation de la sphère circonscrite](figures/shape_orientation.png)

| Inclinaison | Aire de l'ombre | Pc sphère / Pc polygone |
|---|---|---|
| 0° | 9 m² | 16,7 |
| 30° | 26 m² | 5,8 |
| 45° | 33 m² | 4,6 |
| 90° | 39 m² | 3,9 |

**Conclusions**

- La sphère circonscrite surestime la Pc d'un facteur **3,9 à 17** (jusqu'à 19 à 3σ).
- Quand σ est grand devant le corps, la gaussienne est presque uniforme sur l'ombre et la Pc est proportionnelle à l'aire :

$$\frac{P_{c,\text{sphère}}}{P_{c,\text{polygone}}} \approx \frac{\pi R^2}{A_{\text{ombre}}}$$

- Si les dimensions et l'orientation sont connues, le polygone donne la Pc exacte. Un disque de même aire n'est pas un substitut sûr : il sous-estime en queue de distribution (jusqu'à 11 % à 3σ).

**Limites** : formes convexes uniquement ; orientation supposée connue ; une seule valeur de σ.

## 7. Étape 2 : construire la covariance par un filtre de Kalman étendu

Dans toutes les études précédentes, la covariance était **posée à la main** (par exemple σ = 100 m sur chaque axe). En réalité, elle sort d'une **détermination d'orbite** : des mesures bruitées d'un capteur au sol sont combinées à un modèle de dynamique. C'est le rôle du filtre de Kalman.

**Le filtre** alterne deux étapes. La **prédiction** fait avancer l'état avec la vraie dynamique et la covariance avec $\Phi$ ; l'incertitude grandit :

$$\mathbf{x}^- = f(\mathbf{x}^+), \qquad P^- = \Phi\,P^+\,\Phi^{T} + Q$$

La **mise à jour** compare la mesure $\mathbf{z}$ à la mesure attendue $h(\mathbf{x}^-)$, puis corrige l'état en pondérant prédiction et mesure selon leurs incertitudes ; l'incertitude diminue :

$$\mathbf{y} = \mathbf{z} - h(\mathbf{x}^-), \qquad S = H P^- H^{T} + R, \qquad K = P^- H^{T} S^{-1}$$

$$\mathbf{x}^+ = \mathbf{x}^- + K\,\mathbf{y}, \qquad P^+ = (I - KH)\,P^-\,(I - KH)^{T} + K R K^{T}$$

$H = \partial h / \partial \mathbf{x}$ est la matrice de mesure, $R$ la précision du capteur, $K$ le gain de Kalman (la part de l'écart qu'on croit, convertie en correction de l'état). C'est un filtre **étendu** (EKF) : l'état est propagé et traduit avec les vraies fonctions non linéaires, seule la covariance utilise leurs dérivées $\Phi$ et $H$.

**Le capteur** est un radar au sol qui mesure la distance $\rho$, l'azimut et l'élévation de l'objet, avec $\mathbf{d}$ le vecteur station → satellite exprimé dans le repère local (est, nord, vertical) de la station, qui tourne avec la Terre :

$$\rho = \lVert \mathbf{d} \rVert, \qquad \mathrm{az} = \arctan\frac{d_E}{d_N}, \qquad \mathrm{el} = \arcsin\frac{d_U}{\rho}$$

**Expérience** ([notebook 06](notebooks/06_kalman_orbite.ipynb)). Un radar à Toulouse (± 10 m, ± 0,02°) observe un satellite en orbite polaire à 700 km pendant un passage : 58 mesures sur 10 min, au-dessus de 10° d'élévation. Le filtre part d'un état faux d'environ 1 km et 1 m/s.

![EKF : erreur réelle et enveloppe ±3σ](figures/ekf_errors.png)

**Résultats**

- L'incertitude de position passe d'environ 1000 m à **35 m (radial), 22 m (le long de l'orbite) et 95 m (normal)** à la fin du passage. Elle atteint 11 m en radial quand le satellite passe presque à la verticale de la station.
- L'erreur réelle reste dans l'enveloppe ±3σ pendant tout le passage.
- Sur 50 passages simulés, le filtre est **cohérent** : la covariance annoncée correspond aux erreurs réelles. On le vérifie avec l'erreur normalisée (NEES, 6 attendu) et l'innovation normalisée (NIS, 3 attendu) :

$$\mathrm{NEES} = \mathbf{e}^{T} P^{-1} \mathbf{e} = 5{,}64, \qquad \mathrm{NIS} = \mathbf{y}^{T} S^{-1} \mathbf{y} = 3{,}03$$

**Ce que cela apporte** : une covariance réaliste est **très anisotrope**, loin du σ identique sur les trois axes utilisé dans les études H1 à H4. La suite est de propager cette covariance jusqu'à une rencontre et de mesurer de combien la Pc change par rapport à une covariance posée à la main.

**Limites** : Terre sphérique, pas de réfraction atmosphérique, un seul passage et une seule station, bruit de modèle nul (la dynamique simulée et celle du filtre sont identiques).

## Installation

Testé sous Windows avec Python 3.14.

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
pip install -e .
```

`pip install -e .` installe le package `pc` en mode éditable : il est importable depuis les notebooks et les tests.

## Utilisation

Lancer les tests :

```powershell
pytest
```

| Notebook | Étude | Durée indicative |
|---|---|---|
| [pc_validation](notebooks/pc_validation.ipynb) | validation de Foster, plan de rencontre, dilution | quelques secondes |
| [02_incertitude_vitesse](notebooks/02_incertitude_vitesse.ipynb) | H3 : incertitude sur les vitesses | ≈ 25 min (étude approfondie) |
| [03_propagation_banane](notebooks/03_propagation_banane.ipynb) | H2 : incertitude propagée | environ 1 h avec 200 000 tirages |
| [04_rencontres_lentes](notebooks/04_rencontres_lentes.ipynb) | H1 : rencontres lentes | environ 5 min |
| [05_forme_des_corps](notebooks/05_forme_des_corps.ipynb) | H4 : objets non sphériques | quelques secondes |
| [06_kalman_orbite](notebooks/06_kalman_orbite.ipynb) | Étape 2 : filtre de Kalman étendu | moins d'une minute |

Exemple d'appel (unités : m, m/s, m²) :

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
    encounter.py            plan de rencontre, projection, instant de plus proche approche, durée de rencontre
    foster.py               Pc de Foster sur un disque ou un polygone, version avec covariance propagée, version moyennée sur les vitesses (H3)
    montecarlo.py           Monte Carlo 2D, 3D, 6D et propagé
    propagation.py          dynamique (gravité + J2), Runge-Kutta 4, matrice de transition Φ
    shapes.py               silhouettes de parallélépipèdes, somme de Minkowski (H4)
    kalman.py               prédiction et mise à jour du filtre de Kalman
    radar.py                mesure radar (distance, azimut, élévation) et sa matrice H
    orbit_determination.py  simulation d'un passage radar et EKF orbital
tests/                      tests unitaires (pytest), un fichier par module
notebooks/                  une étude par notebook
figures/                    figures produites par les notebooks
```

## Références

- J. L. Foster et H. S. Estes, *A parametric analysis of orbital debris collision probability and maneuver rate for space vehicles*, NASA JSC-25898, 1992.
- M. R. Akella et K. T. Alfriend, « Probability of collision between space objects », *Journal of Guidance, Control, and Dynamics*, vol. 23, n° 5, 2000.
- M. S. Balch, R. Martin et S. Ferson, « Satellite conjunction analysis and the false confidence theorem », *Proceedings of the Royal Society A*, vol. 475, 2019.
- V. T. Coppola, « Including Velocity Uncertainty in the Probability of Collision Between Space Objects », AAS 12-247, 2012.
- V. T. Coppola, « Evaluating the Short Encounter Assumption of the Probability of Collision Formula », AAS 12-248, 2012.
- J. L. Junkins, M. R. Akella et K. T. Alfriend, « Non-Gaussian error propagation in orbital mechanics », *Journal of the Astronautical Sciences*, vol. 44, n° 4, 1996.
- R. E. Kalman, « A New Approach to Linear Filtering and Prediction Problems », *Journal of Basic Engineering*, vol. 82, 1960.
- B. D. Tapley, B. E. Schutz et G. H. Born, *Statistical Orbit Determination*, Elsevier Academic Press, 2004.
- Y. Bar-Shalom, X. R. Li et T. Kirubarajan, *Estimation with Applications to Tracking and Navigation*, Wiley, 2001.
