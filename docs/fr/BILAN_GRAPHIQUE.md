# Jusqu’où la liberté de construire l’idéogramme explique-t-elle le résultat ?

[Voir le code réel et trois témoins côte à côte](../../output/symetries.html) · [Protocole des calculs](PROTOCOLE_GRAPHIQUE.md) · [Bilan précédent](BILAN.md)

## Verdict

**Réfutation partielle.** Notre moteur trouve des codes fictifs qui dépassent le standard sur les deux scores, parfois avec une même grandeur pour les deux. Toutefois, les résultats comparables restent rares. La conclusion numérique dépend notamment de la règle retenue pour comparer deux découvertes.

Le résultat de référence le plus directement comparable au bilan précédent passe de **16 à 28 succès sur 2 850 168** dans le modèle pondéré élargi. En comptant aussi les combinaisons où un meilleur score compense un score plus faible, on obtient **159 succès**, soit environ **1 sur 17 926**. En laissant le moteur choisir le résultat le plus flatteur parmi huit analyses et en recalibrant ce choix, on obtient **185 succès**, soit **1 sur 15 406**. Ces comparaisons posent des questions différentes.

Les nombres incluent le code standard. Il s’agit de fréquences sur des univers finis définis à partir du code observé. Aucune valeur de ce document ne remplace la p-value de l’article. En particulier, les critères inspirés par la lecture des résultats, les quatre familles de motifs et la sélection de l’objet biologique ne sont pas intégralement calibrés.

## 1. Mettre les représentations graphiques en concurrence

L’[annexe B de 2013](https://arxiv.org/pdf/1303.6739#page=12) indique neuf versions, évoque des changements de sens de classement et des partitions par position, sans donner la liste complète de toutes les opérations. G2 est une reconstruction explicite parmi d’autres. La coupure II est notre hypothèse. Les autres élargissements servent à mesurer la sensibilité de la conclusion.

Une série rassemble les codons synonymes partageant les deux premières bases. On conserve ici la convention euplotide de la figure 7a, qui regroupe TGA avec TGY, y compris pour les témoins. Les chiffres romains indiquent le nombre de codons par série. On classe les séries par grandeur croissante à l’intérieur de chaque classe. À chaque étape, le standard et les témoins ont les mêmes possibilités. Les deux populations MS et tMS se recouvrent, elles ne sont pas deux réplications indépendantes.

| Niveau | Choix cumulés | Nombre de dispositions et de grandeurs avant ex æquo |
|---|---|---:|
| G0 | IV face à III, II, I, tri par nucléons, comme au premier bilan | 1 |
| G1 | Ajouter IV face à I, II, III | 2 |
| G2 | Ajouter II face à IV, III, I et les six coupures par les classes TC/AG, TA/CG ou TG/AC en première ou deuxième position | 9 |
| G3 | Toutes les permutations des trois classes opposées à IV ou II, et les deux sens de classement des classes dans les six coupures par lettres | 24 |
| G4 | Refaire les 24 dispositions en triant aussi par protons ou par neutrons | 72 |

Les ex æquo internes à une classe sont tous parcourus. Le score crédite séparément un miroir et une demi-translation, à chaque fois avec identité ou échange uniforme de deux paires de lettres. Une symétrie sur alphabet complet vaut la longueur de la chaîne. Une chaîne binaire ou une symétrie par identité après projection binaire vaut la moitié. Le score perd un tiers de longueur par égalité adjacente de grandeur au sein d’une classe dans une même bande. Il est divisé par deux si une chaîne ne présente aucune symétrie. Le programme conserve les valeurs en sixièmes de point.

### Pourquoi le standard passe de 34⅔ à 37⅓

Les quatre chaînes du code standard rapportent **12, 4, 8 et 16 points** dans les deux cas. Avec les nucléons, l’ex æquo glutamine/lysine coûte 16/3. Avec les neutrons, l’ex æquo proline/valine coûte 8/3. Le gain de 2⅔ points provient entièrement de la longueur de la bande frappée par la pénalité. Il n’y a pas de symétrie supplémentaire. C’est une sensibilité du barème. La disposition des auteurs reste à égalité pour la première place parmi les 24 dispositions triées par nucléons, avec celle qui inverse le sens de classement des trois classes de la bande longue.

### Comparaison des distributions

Le tMS élargi impose une borne sur les différences de polarité lors d’une substitution, pondérée par sa position et son type. MS donne un poids uniforme. Les deux seuils élargis autorisent un écart-type au-delà du coût du standard. Le seuil strict limite le coût à celui du standard. Les deux mesures conservent les codons synonymes, les arrêts et la dégénérescence propre à chaque acide aminé.

| Niveau | Seuil graphique réel | Au moins ce score graphique, tMS élargi | Les deux seuils, tMS élargi | Les deux seuils, MS élargi |
|---|---:|---:|---:|---:|
| G0 | 34⅔ | 10 691 | 16 | 53 |
| G1 | 34⅔ | 13 139 | 20 | 78 |
| G2 | 34⅔ | 20 977 | 27 | 364 |
| G3 | 34⅔ | 29 461 | 38 | 836 |
| G4 | 37⅓ | 29 179 | 28 | 455 |
| Effectif total | | 2 850 168 | 2 850 168 | 10 040 514 |

Le score arithmétique demandé est un rang de quatre égalités linéairement indépendantes dans le catalogue initial de 192 contrastes, en choisissant une grandeur commune pour ces égalités. Le tri graphique peut faire un autre choix. En G4, conserver le seuil graphique historique au lieu de réoptimiser le standard donnerait 126 succès en tMS élargi et 1 864 en MS élargi. La diminution entre G3 et G4 s’explique par la hausse du seuil réel.

**Contrôle à grandeur commune.** Si le même choix doit servir aux deux scores, la meilleure option du standard satisfaisant le rang quatre est le nucléon. Le couple à égaler est alors (4, 34⅔). On compte 38 succès sous tMS élargi et 544 sous MS élargi. Il s’agit du même nombre que G3 sous tMS par coïncidence. Seuls cinq de ces 38 utilisent les nucléons pour les deux critères. Les 33 autres se répartissent entre protons et neutrons.

**Contrôle supplémentaire de la figure 5b.** Si l’on exige en plus un triple et un reste de même total avec une symétrie de découpage au moins égale à 8, il ne reste que le standard et l’échange glutamine/lysine sous les deux filtres élargis en G4. La grandeur de ce contrôle local est libre. L’ajouter après examen des résultats change la cible. Les auteurs excluent le triple 333 de leur score principal.

## 2. Un concurrent concret

Le témoin tMS 248878 réalise un rang de **5 en protons** contre 4 pour le standard, et un score graphique de **38** contre 37⅓. Il est le seul à faire strictement mieux sur les deux dimensions dans le tMS élargi. Il ne fait pas partie du tMS strict. Son score graphique repose sur la classe II opposée aux classes IV, III et I, qui est précisément la disposition ajoutée à titre d’hypothèse.

~~~text
TATCGAAGCTAT      AGTAAAAAATGA
CGCGGACTTATA      CTGCGCTCGTGT
~~~

Les deux premières chaînes sont des palindromes. Les quatre scores sont 12, 12, 12 et 6, avec une pénalité de 4. Ce témoin échoue au contrôle local supplémentaire de la figure 5b. Le code MS 1603616 obtient quant à lui un rang de 5 et une note de 42 en utilisant les neutrons pour les deux opérations. Il passe le filtre MS strict. Ces exemples sont sélectionnés parmi les meilleurs résultats. Ils n’établissent aucune viabilité biologique.

## 3. Que veut dire « aussi remarquable » ?

Un code qui gagne nettement en arithmétique mais manque le seuil graphique d’un point échoue au décompte des deux seuils. Nous avons donc ajouté un second classement, défini avant le nouveau balayage graphique.

Pour chaque code, on calcule séparément les proportions de codes atteignant au moins son rang arithmétique et au moins sa note graphique. On multiplie ces deux proportions pour former un **score de classement**. Puis on dénombre, dans la population réelle de témoins, tous les codes ayant un produit aussi petit ou plus petit que celui du standard. Les ex æquo sont inclus. Le produit lui-même n’est jamais interprété comme une probabilité conjointe. La calibration empirique conserve les dépendances entre les deux résultats.

| Modèle | Effectif | Deux seuils G4 | Classement compensatoire G4 | Choix entre G0 et G4 recalibré | Choix entre huit analyses recalibré |
|---|---:|---:|---:|---:|---:|
| tMS élargi | 2 850 168 | 28 | 159 | 87 | 185 |
| MS élargi | 10 040 514 | 455 | 1 656 | 500 | 848 |
| tMS strict | 1 402 | 1 | 1 | 1 | 3 |
| MS strict | 155 786 | 6 | 11 | 1 | 2 |

Pour recalibrer le choix du périmètre, chaque code retient son meilleur rang compensatoire parmi les niveaux considérés. On compte ensuite les codes dont le meilleur rang est au moins aussi favorable que celui du standard. Les cinq premiers tests sont les niveaux graphiques G0 à G4. Les trois suivants sont les catalogues arithmétiques de la section 4, couplés à G4. Le meilleur rang du standard sous tMS élargi vient de G0 (52). On passe de 52 à 87 puis 185 lorsque les témoins peuvent eux aussi choisir leur analyse. Le résultat corrigé peut rester plus rare que G4 seul. Il faut le comparer au meilleur résultat brut, et non à G4 imposé.

Le choix entre les trois catalogues supplémentaires est évalué après le premier balayage. La correction est limitée à ces huit analyses. Elle ne contient pas le choix de la métrique, du modèle biologique, des seuils ni celui de l’objet étudié.

## 4. Reconstruire les règles arithmétiques

Le code standard obtient ses quatre succès dans les 33 contrastes directement inspirés des figures. Les 159 autres ne lui en donnent aucun. Mais les doublons ont été éliminés en faveur des premières lignes. Supprimer ces lignes efface donc aussi des tests qui se déduisent naturellement des règles générales.

Nous avons régénéré les partitions binaires sans inclure les figures à la main. Deux égalités, celles des figures 8a et 8b, réapparaissent. Nous avons ensuite conservé ensemble les rotations d’un codon, par exemple TGG, GGT et GTG. Le moteur parcourt toutes les bipartitions en deux ensembles de même taille qui respectent cette règle, d’abord sur les 28 codons ayant une ou trois bases distinctes, puis sur les 36 autres. Les ensembles de départ restent inspirés de la figure 5.

| Catalogue, graphique G4 | Rang réel | Rang au moins égal, tMS élargi | Deux seuils | Classement compensatoire | Fréquence compensatoire |
|---|---:|---:|---:|---:|---:|
| 174 contrastes binaires | 2 | 307 179 | 2 761 | 9 358 | 1 sur 305 |
| Ajouter 210 divisions des 28 codons | 5 | 371 622 | 3 568 | 16 851 | 1 sur 169 |
| Ajouter 462 divisions des 36 autres | 9 | 18 708 | 173 | 709 | 1 sur 4 020 |

Sous MS élargi, les fréquences compensatoires correspondantes sont de 1 sur 177, 1 sur 122 et 1 sur 2 463. Avec les 846 contrastes, les neuf égalités arithmétiques du standard sont toutes obtenues en nucléons. Deux viennent du catalogue binaire, trois partagent les 28 codons en moitiés de 703 et quatre partagent les 36 autres en moitiés de 999. Ces neuf contraintes ont un rang linéaire de neuf après retrait des sommes constantes par classe de dégénérescence. Les valeurs 703 et 999 sont imposées par les totaux dès que l’égalité est réalisée. Elles ne constituent donc pas neuf coïncidences décimales indépendantes.

Le point notable est le changement de sélectivité lorsqu’on inclut les rotations des 36 codons. Un catalogue plus large peut avantager davantage le code réel que les témoins. La fréquence finale ne varie donc pas forcément dans le même sens que le nombre d’essais.

### Une égalité que l’on peut vérifier à la main

Deux des divisions de somme 999 se déduisent l’une de l’autre en échangeant ces triplets de codons.

| Rotations | Acides aminés | Nucléons des chaînes |
|---|---|---:|
| TGG, GGT, GTG | Trp, Gly, Val | 130 + 1 + 43 = 174 |
| AGG, GGA, GAG | Arg, Gly, Glu | 100 + 1 + 73 = 174 |

La glycine se simplifie. L’égalité revient à **130 + 43 = 100 + 73**. Les deux côtés resteraient égaux sans la convention de proline.

Avec les deux triplets fixés, 52 252 codes sur 2 850 168 réalisent une égalité de nucléons à valeur quelconque (1,83 %). Si l’on choisit la base répétée et deux bases isolées distinctes, il y a douze comparaisons. 373 102 codes en réussissent au moins une (13,09 %). Si la grandeur est également libre, ce nombre atteint 1 280 713 (44,93 %). Sous MS élargi, on obtient 45,46 %. Ce résultat concerne l’échange local entre deux triplets. Il ne mesure pas la fréquence de quatre divisions simultanées en moitiés égales.

## 5. Bilan des quatre catégories

- **Ordre biologique établi.** Les trois invariances conditionnelles et la structure de Rumer du premier bilan restent acquises dans le modèle choisi. La fréquence du classement G4 dépend de la pondération des erreurs. Elle passe de 1 sur 17 926 sous tMS élargi à 1 sur 6 063 sous MS élargi. Nous n’attribuons pas ces écarts à une causalité évolutive précise.
- **Hypothèse biologique à tester.** Avec le filtre supplémentaire de variation de masse, les classements compensatoires G4 donnent 6 succès sur 1 030 165 en tMS élargi et 140 sur 2 285 903 en MS élargi. L’hypothèse ne rend pas les observations plus ordinaires. Aucune nouvelle loi biologique crédible n’émerge de ces calculs.
- **Liberté de recherche.** La structure à 174 est un exemple où la sélection suffit à rendre une égalité courante. Sur les scores combinés, on trouve des concurrents mais la correction ne rend pas les meilleurs résultats banals.
- **Singularité résiduelle.** Le choix entre huit analyses donne environ 1 sur 15 406 et 1 sur 11 840 pour les deux modèles élargis. C’est environ 13,9 et 13,5 bits de surprise descriptive. Ces chiffres ne se soustraient pas aux 45,25 bits publiés car les événements et les modèles diffèrent.

**Prochaine expérience prioritaire.** Tester la dépendance au choix de la structure euplotide et de la règle de classement par masse. Il faudrait en particulier distinguer ce que la construction prédit sur un code variant décrit ultérieurement de ce qui a été choisi en connaissant déjà ce code. La chronologie des publications devient aussi importante que l’élargissement du moteur.

## Reproduction et contrôles

Repartir des fichiers produits par le [premier bilan](BILAN.md). Les deux grilles de calcul occupent environ 155 Mo et peuvent être recréées localement.

~~~powershell
python analysis/graphique.py
python analysis/bilan_graphique.py
python analysis/rotations.py
python analysis/selection.py
python analysis/orbites.py
python analysis/check_graphique.py
python analysis/fiche_graphique.py
~~~

Les deux chemins de calcul retrouvent G0 sur tous les codes. Un second algorithme énumère les ordres et mesure les symétries directement sur les lettres pour 65 codes, dont les témoins présentés. Les rangs sont contrôlés par une décomposition matricielle sur les mêmes codes et la calibration par tri direct sur les deux populations strictes.

[Résultats graphiques](../../output/graphiques.json) · [Catalogues de rotations](../../output/cycles.json) · [Sélection des huit analyses](../../output/selection.json) · [Triplets de codons](../../output/orbites.json) · [Détail des chaînes](../../output/verification_grille.json)
