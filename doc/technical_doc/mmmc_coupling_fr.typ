#set document(
  title: "Couplage hybride MMMC : fonctionnement et limites",
  author: "UltimateEPM contributors",
)

#set page(
  paper: "a4",
  margin: (x: 2.1cm, y: 1.9cm),
  numbering: "1",
)
#set text(size: 10.5pt, lang: "fr")
#set par(justify: true, leading: 0.65em)
#set heading(numbering: "1.1")
#set outline(indent: auto)

#align(center)[
  #v(2.3cm)
  #text(size: 23pt, weight: "bold")[Couplage hybride MMMC]
  #v(0.35cm)
  #text(size: 15pt)[Fonctionnement ADMC--PBMC, diagnostics et limites]
  #v(1cm)
  #text(size: 10pt)[État de l'implémentation dans UltimateEPM]
  #v(1fr)
  #text(size: 9pt)[Sources principales : `src/MMMC`]
  #v(0.8cm)
]

#pagebreak()
#outline(title: [Sommaire])
#pagebreak()

= Objectif du couplage

MMMC fait coexister deux descriptions du transport de porteurs dans une même
simulation de dispositif :

- *PBMC* décrit explicitement l'énergie, la vallée ou bande, le vecteur d'onde,
  la vitesse microscopique et les mécanismes de scattering ;
- *ADMC* décrit une marche drift--diffusion sur-amortie. Il conserve la
  position, la mobilité, la diffusion et la vitesse de dérive, mais ne possède
  ni impulsion ni énergie cinétique microscopique.

Le domaine est partagé spatialement entre les deux modèles. Lorsqu'un porteur
change de région, son état est converti et son poids numérique est conservé.
Le couplage est nécessairement statistique : une conversion ADMC vers PBMC
doit reconstruire un état microscopique qui n'existe pas dans ADMC, tandis
qu'une conversion PBMC vers ADMC détruit volontairement cette information.

Le domaine ADMC doit rester proche de l'équilibre thermique local. Les régions
à porteurs chauds, à distribution fortement hors équilibre ou à ionisation par
impact doivent rester PBMC.

== Invariants

Une conversion conserve :

- l'identifiant du porteur ;
- son type, électron ou trou ;
- sa position et son temps ;
- son poids numérique $w$ ;
- sa charge signée $w s_q q_e$, avec $s_q=-1$ pour un électron et $s_q=+1$
  pour un trou ;
- les informations de maillage et de contact nécessaires à la simulation.

La conservation du poids total est nécessaire, mais elle ne garantit ni une
densité continue ni une balance correcte des flux à l'interface.

= Sémantique des vitesses

Les vitesses exportées par les deux modèles n'ont pas la même signification.

Pour ADMC, pendant un pas $Delta t$,

$ Delta bold(r) = bold(v)_d Delta t + sqrt(2 D Delta t) bold(xi), $

où $bold(xi)$ est un vecteur gaussien standard. La valeur exportée comme
vitesse totale est

$ bold(v)_"step" = frac(Delta bold(r), Delta t)
  = bold(v)_d + sqrt(frac(2D, Delta t)) bold(xi). $

Il s'agit d'un déplacement fini divisé par le pas de temps. Sa partie aléatoire
croît comme $Delta t^(-1/2)$ lorsque le pas diminue.

PBMC exporte au contraire une vitesse microscopique de groupe. Le déplacement
utilise une intégration de la vitesse, puis le scattering peut modifier l'état
stocké. Un histogramme brut des normes de vitesse PBMC et ADMC ne compare donc
pas la même grandeur physique.

= Partition spatiale

== Boîte de transport

La politique actuelle utilise une boîte alignée sur les axes. La syntaxe
générale est :

```yaml
mmmc:
  box_method: PBMC
  transport_bbox_um:
    x_min: 0.0
    x_max: 1.0
    y_min: 0.0
    y_max: 0.25
    z_min: 0.0
    z_max: 0.0
```

`box_method` définit le modèle à l'intérieur :

- `PBMC` : PBMC dedans, ADMC dehors ;
- `ADMC` : ADMC dedans, PBMC dehors.

La syntaxe historique `mmmc.pbmc_bbox_um` reste disponible. Elle signifie
toujours PBMC à l'intérieur et ne peut pas être combinée avec
`box_method: ADMC`.

== Buffer probabiliste

Un buffer extérieur de largeur $W$ est défini par
`mmmc.bbox_buffer_width_um`. Pour une boîte PBMC, si $d$ est la distance à
l'extérieur de la boîte et $u = clamp(d/W, 0, 1)$, la probabilité spatiale
ADMC vaut

$ p_"ADMC"(u) = u^2 (3 - 2u). $

Pour une boîte ADMC, cette fonction est inversée. Elle est continue avec une
dérivée continue aux extrémités du buffer.

Chaque particule reçoit un seuil reproductible $h(i,s)$ obtenu à partir de son
identifiant $i$ et de la graine $s$. Elle sélectionne ADMC lorsque

$ p_"ADMC"(bold(r)) >= h(i,s). $

Le seuil n'est pas redessiné à chaque pas. Chaque particule possède donc une
surface de changement stable, distribuée dans le buffer.

La boîte définit trois zones :

#table(
  columns: (1.2fr, 1.4fr, 2.4fr),
  align: (left, left, left),
  table.header([Zone], [Probabilité spatiale], [Propriété]),
  [PBMC pure], [$p_"ADMC"=0$], [Le modèle propriétaire est obligatoirement PBMC.],
  [Buffer], [$0 < p_"ADMC" < 1$], [Les deux modèles sont autorisés.],
  [ADMC pure], [$p_"ADMC"=1$], [Le modèle propriétaire est obligatoirement ADMC.],
)

= Déroulement d'un pas MMMC

Un pas complet effectue actuellement :

1. le transport d'un pas de toutes les particules PBMC ;
2. le transport d'un pas de toutes les particules ADMC ;
3. le traitement des frontières externes et des contacts ;
4. l'évaluation de la politique spatiale aux nouvelles positions ;
5. le filtrage directionnel des conversions dans le buffer ;
6. la conversion des particules acceptées ou forcées ;
7. le calcul des courants, charges, historiques et diagnostics.

La décision est donc prise après un pas complet du modèle source. Le temps
exact de premier franchissement à l'intérieur du pas n'est pas résolu.

L'affectation initiale des particules aux deux modèles est différente d'un
crossing : elle applique directement la politique spatiale, sans filtre
d'acceptation, et elle n'est pas comptée comme un transfert physique.

= Conversion des états

== PBMC vers ADMC

Cette conversion est un coarse-graining. La position, le temps, le type et le
poids sont conservés, mais l'énergie, le vecteur d'onde et la vallée n'ont pas
d'équivalent ADMC et sont perdus.

L'implémentation copie transitoirement la vitesse PBMC dans les champs de
vitesse ADMC. Au pas ADMC suivant, la mobilité, la diffusion et la dérive sont
recalculées à partir de l'environnement local. Une sortie effectuée exactement
entre la conversion et ce recalcul peut donc voir une sémantique de vitesse
transitoire imparfaite.

== ADMC vers PBMC

La vitesse de déplacement ADMC ne doit pas être copiée dans PBMC : elle
contient un incrément brownien qui dépend de $Delta t$. La conversion construit
un nouvel état PBMC à partir d'une distribution thermique conditionnée par le
flux incident.

Si $bold(n)$ est la normale dirigée vers la région PBMC, la distribution cible
est

$ f_"cross"(bold(v)) = C (bold(v) dot bold(n)) f_"thermal"(bold(v)),
  quad bold(v) dot bold(n) > 0. $

Dans l'échantillonneur parabolique actuel :

- l'énergie suit une loi Gamma de forme 2 et d'échelle $k_B T$ ;
- la direction est pondérée en cosinus sur l'hémisphère entrant ;
- toute vitesse créée vérifie $bold(v) dot bold(n) > 0$.

Cette construction évite d'injecter immédiatement vers l'extérieur une
particule nouvellement PBMC. Elle ne garantit pas à elle seule la continuité
du flux d'ensemble.

La normale est automatiquement inversée lorsque le modèle placé dans la boîte
est inversé. Aux coins, la face correspondant à la plus grande distance
extérieure est choisie.

= Acceptation directionnelle des crossings

== Configuration

Le filtre expérimental est configuré par :

```yaml
mmmc:
  bbox_buffer_width_um: 0.05
  crossing_acceptance:
    mode: manual
    pbmc_to_admc: 1.0
    admc_to_pbmc: 0.01
```

Chaque valeur doit appartenir à $[0,1]$. Les valeurs par défaut sont égales à
un et reproduisent le fonctionnement non filtré.

Pour chaque changement de modèle demandé dans le buffer, un tirage
reproductible dépend de l'identifiant, de la direction, de la graine et du
numéro de pas. Si le tirage est refusé, la particule conserve son modèle source
pendant ce pas et pourra retenter aux pas suivants.

Pour l'équilibre à champ nul, le mode automatique s'active avec :

```yaml
mmmc:
  crossing_acceptance:
    mode: equilibrium_flux
    pbmc_to_admc: 1.0
```

La valeur ADMC vers PBMC est alors calculée localement selon

$ a_(A P) = clamp(a_(P A) angle.l v_n^+ angle.r sqrt((pi Delta t)/D), 0, 1), $

où $D$ est la diffusion ADMC et $angle.l v_n^+ angle.r$ le flux incident PBMC
par unité de densité. Ce dernier est obtenu à partir de la température, des
populations de vallées et des masses effectives projetées sur la normale locale.
Le paramètre manuel `admc_to_pbmc` est ignoré dans ce mode. Cette loi corrige
la dissymétrie des flux d'essai à champ nul ; elle ne constitue pas encore une
loi générale hors équilibre ou à champ non nul.

== Conversions forcées

L'acceptation ne s'applique que dans le buffer. Dans une région pure, la
conversion vers le modèle propriétaire est toujours forcée. Cette règle évite
qu'une particule soit transportée au pas suivant par le mauvais modèle au
coeur d'une région pure.

Ainsi, pour une boîte PBMC et
`crossing_acceptance.admc_to_pbmc: 0.0` :

- aucune conversion ADMC vers PBMC n'est acceptée dans le buffer ;
- une particule ADMC peut traverser le buffer ;
- dès qu'elle atteint la boîte PBMC pure, elle est obligatoirement convertie.

La valeur zéro ne désactive donc pas tous les transferts ADMC vers PBMC. Elle
transforme le buffer en zone d'hystérésis unidirectionnelle : PBMC vers ADMC
peut changer dans le buffer, tandis qu'ADMC vers PBMC ne change qu'à sa limite
intérieure.

== Algorithme résumé

```text
évaluer le modèle cible à la nouvelle position
si cible == modèle courant :
    ne rien faire
sinon :
    compter une tentative
    si la position est dans une région pure :
        accepter obligatoirement
    sinon si tirage < acceptation(direction) :
        accepter
    sinon :
        conserver le modèle source
si accepté :
    convertir l'état et compter le transfert
```

== Dépendance au pas de temps

La probabilité actuelle est appliquée à chaque tentative et non à un événement
de premier franchissement unique. Après un refus, une particule peut retenter
au pas suivant. Le délai moyen associé est donc approximativement

$ tau_"accept" approx frac(Delta t, a), $

pour une petite probabilité $a$. Une même valeur de configuration ne représente
pas le même taux physique lorsque $Delta t$ change.

Pour rendre l'acceptation indépendante du pas, il faudrait configurer un taux
$lambda$ en $s^(-1)$ et utiliser

$ a(Delta t) = 1 - exp(-lambda Delta t). $

Une probabilité de référence $a_0$ définie au pas $Delta t_0$ se transforme en

$ a(Delta t) = 1 - (1-a_0)^(Delta t / Delta t_0). $

Exemple : $a_0=0.01$ à $Delta t_0=10^(-15)$ s correspond à environ
$a=0.001005$ à $Delta t=10^(-16)$ s.

= Champ électrique et contacts

En mode gelé,

```yaml
simulation:
  frozen_field_mode: true
```

le champ est actuellement fixé à zéro et Poisson n'est pas réévalué pendant le
transport. Une extension future pourra charger un champ initial ou un champ du
maillage.

Un benchmark fermé peut désactiver tous les contacts collecteurs :

```yaml
contacts:
  collecting:
    anode: false
    cathode: false
```

Cette configuration est autorisée uniquement en champ gelé. Les frontières
externes utilisent alors le modèle de réflexion configuré. En mode normal, au
moins un contact collecteur reste obligatoire.

L'injection ADMC vers PBMC actuelle est adaptée au champ nul. Sous champ non
nul, elle devra utiliser une distribution thermique pondérée par le flux et
décalée par la dérive locale. La vitesse brownienne finie d'ADMC ne doit pas
être ajoutée directement.

= Condition de validité macroscopique

Pour un matériau uniforme à l'équilibre, le couplage devrait vérifier

$ n_"PBMC" = n_"ADMC", quad
  bold(J)_"PBMC" dot bold(n) = bold(J)_"ADMC" dot bold(n). $

La balance détaillée d'une interface filtrée s'écrit, pour des populations
cibles $N_P^*$ et $N_A^*$,

$ N_P^* k_(P A) a_(P A) = N_A^* k_(A P) a_(A P), $

où $k$ représente le taux brut de tentatives et $a$ l'acceptation effective.

Les essais en champ nul ont montré les faits suivants :

- supprimer la collecte aux contacts restaure exactement la conservation du
  poids total, mais ne corrige pas la rupture de densité à l'interface ;
- la distribution PBMC conditionnée par le flux réduit les retours immédiats,
  sans suffire à équilibrer les populations ;
- diminuer l'acceptation ADMC vers PBMC réduit fortement les recrossings et le
  saut de densité ;
- même avec une acceptation nulle dans le buffer, les conversions forcées dans
  la région PBMC peuvent maintenir un flux ADMC vers PBMC trop élevé ;
- une probabilité scalaire appliquée uniquement dans le buffer ne peut donc pas
  toujours imposer la balance détaillée souhaitée.

= Contraintes sur le pas PBMC

Le scattering PBMC utilise

$ P_"Gamma" = 1 - exp(-Gamma Delta t) $

et applique au plus un événement par pas. Le code vérifie au démarrage
$Gamma_"max" Delta t$ :

#table(
  columns: (1.2fr, 2.8fr),
  align: (left, left),
  table.header([Intervalle], [Comportement]),
  [$Gamma_"max" Delta t <= 0.05$], [Pas recommandé, aucun message.],
  [$0.05 < Gamma_"max" Delta t <= 0.10$], [Avertissement sur `stderr`.],
  [$Gamma_"max" Delta t > 0.10$], [Configuration refusée.],
)

Cette vérification utilise le maximum pré-calculé à l'initialisation. Le code
ne publie pas encore le maximum réel de $Gamma(E) Delta t$ rencontré pendant
le run. Une surveillance runtime serait souhaitable.

= Diagnostics d'interface

Chaque run MMMC écrit `interface_diagnostics.csv`. Les principales colonnes
sont :

#table(
  columns: (1.8fr, 2.7fr),
  align: (left, left),
  table.header([Colonnes], [Interprétation]),
  [`pbmc_particle_count`, `admc_particle_count`], [Populations numériques après conversion.],
  [`pbmc_total_weight`, `admc_total_weight`], [Poids physique représenté par chaque modèle.],
  [`pbmc_buffer_*`, `admc_buffer_*`], [Occupation du buffer aux extrémités de pas.],
  [`*_attempt_count`], [Changements de modèle demandés avant filtrage.],
  [`*_filter_eligible_count`], [Tentatives situées dans le buffer.],
  [`*_rejected_count`], [Sous-ensemble refusé par l'acceptation.],
  [`pbmc_to_admc_*`, `admc_to_pbmc_*`], [Conversions réellement effectuées.],
  [`net_weight_rate_per_s_*`], [Taux net, positif de PBMC vers ADMC.],
  [`signed_charge_transfer_current_A_*`], [Courant signé associé aux changements de modèle.],
  [`rapid_recross_*_10_steps`], [Transfert inverse du même porteur en dix pas ou moins.],
  [`buffer_exit_count`, `mean_buffer_residence_steps`], [Sorties du buffer et résidence moyenne.],
)

Pour les événements $i$, avec $s_i=+1$ pour PBMC vers ADMC et $s_i=-1$ pour
la direction inverse,

$ R_w = frac(sum_i s_i w_i, Delta t). $

Le courant de transfert vaut

$ I_"transfer" = frac(q_e, Delta t) sum_i s_i sigma_i w_i, $

où $sigma_i=-1$ pour un électron et $sigma_i=+1$ pour un trou. Ce courant est
un diagnostic de changement de modèle : ce n'est ni une densité de courant
surfacique ni le courant de Ramo.

== Interprétation des recrossings

Un recrossing est un transfert accepté suivi d'un transfert opposé du même
porteur en dix pas ou moins. Les tentatives refusées ne sont pas comptées.

La fenêtre est actuellement exprimée en nombre de pas. Elle représente donc
10 fs pour $Delta t=1$ fs, mais seulement 1 fs pour $Delta t=0.1$ fs. Deux runs
à pas différents ne sont pas directement comparables avec cette colonne. La
fenêtre devrait être configurée en temps physique.

La résidence dans le buffer est également détectée aux extrémités de pas. Une
particule traversant tout le buffer dans un seul pas peut ne pas être observée,
et les particules encore présentes à la fin du run ne contribuent pas à une
durée de résidence terminée.

== Profil spatial

Le notebook `python/MMMC/plot_interface_diagnostics.ipynb` calcule un profil
pondéré par `weight` à partir d'un snapshot VTP. Pour un barreau de section
constante, le poids par largeur de bin est proportionnel à la densité.

Le test principal n'est pas seulement la fraction globale ADMC : il faut
vérifier que le profil total est plat de part et d'autre de l'interface. Une
égalité tardive des deux flux obtenue après accumulation massive dans un
modèle constitue un faux équilibre.

= Procédure de validation recommandée

== Équilibre à champ nul

Utiliser :

- un matériau, un dopage et une température uniformes ;
- des frontières externes réfléchissantes ;
- aucun contact collecteur ;
- un champ électrique gelé à zéro ;
- une largeur de buffer grande devant les déplacements caractéristiques.

Le comportement attendu à long terme est :

- poids total constant ;
- profil de densité plat ;
- flux net moyen compatible avec zéro ;
- flux directionnels de même pente ;
- fraction de modèle compatible avec les volumes effectifs ;
- faible taux de recrossings ;
- convergence lorsque $Delta t$, le buffer, l'orientation et la graine varient.

Le test doit être répété en inversant le modèle placé dans la boîte. Une
accumulation qui suit toujours PBMC révèle un biais du couplage plutôt qu'un
effet de géométrie.

== Comparaison des coefficients de transport

Avant d'attribuer tout écart à l'interface, des simulations homogènes PBMC et
ADMC doivent produire des mobilités et coefficients de diffusion compatibles
au même dopage et à la même température. Une interface ne peut pas rendre
identiques deux modèles constitutifs incompatibles dans le volume.

= Limites actuelles

- La politique est bidimensionnelle et fondée sur une boîte alignée sur les
  axes.
- Les conversions sont décidées après des pas complets, sans temps de premier
  passage ni pont brownien.
- L'acceptation répétée est dépendante du pas de temps.
- L'acceptation ne filtre pas les conversions forcées en région pure.
- Une acceptation nulle transforme le buffer en hystérésis asymétrique, mais ne
  supprime pas les conversions forcées.
- Le noyau ADMC vers PBMC n'inclut pas encore une dérive non nulle.
- La fenêtre de recrossing est fixée à dix pas plutôt qu'à une durée physique.
- Le maximum réel de $Gamma Delta t$ n'est pas suivi pendant l'exécution.
- La continuité de densité et la balance détaillée ne sont pas encore imposées
  automatiquement.

= Évolutions proposées

Les améliorations prioritaires sont :

1. remplacer la probabilité par pas par un taux physique $lambda$ ;
2. définir un événement de franchissement unique plutôt qu'une nouvelle
   tentative à chaque extrémité de pas ;
3. traiter un refus à la frontière dure par une réflexion ou un repositionnement du
   côté source, si une interface partiellement perméable est assumée ;
4. exprimer les fenêtres de recrossing et de résidence en temps physique ;
5. publier $max(Gamma Delta t)$ réellement rencontré ;
6. construire l'injection ADMC vers PBMC avec dérive sous champ non nul ;
7. valider systématiquement les deux orientations de boîte, plusieurs pas de
   temps, largeurs de buffer et graines ;
8. envisager une stratégie de splitting/merging ou de poids si la continuité
   du flux ne peut pas être obtenue par une simple probabilité de conversion.

La séparation géométrique stricte, la conservation de charge et la continuité
de flux doivent être évaluées ensemble. Optimiser uniquement le nombre de
recrossings peut produire une interface stable numériquement mais physiquement
incorrecte.
