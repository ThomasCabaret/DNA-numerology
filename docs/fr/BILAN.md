# Que reste-t-il du signal après la recherche de coïncidences ?

*Première série d’expériences. La [suite de l’audit](BILAN_GRAPHIQUE.md) étend les représentations graphiques et mesure l’effet de la sélection entre huit analyses.*

**Bilan expérimental.** La critique explique bien certaines coïncidences prises isolément. L’ensemble reste rare dans nos modèles. Nous avons reproduit des constructions concurrentes, mesuré la sélectivité de la figure 5b et trouvé un réglage optimal de la convention de la proline. Nous n’avons établi ni une origine intentionnelle, ni un mécanisme biologique nouveau, ni l’historique des essais des auteurs.

**Résultat central.** Avec le filtre de polarité pondéré élargi, 16 codes sur 2 850 168, standard compris, atteignent simultanément nos seuils arithmétique et graphique. C’est environ **1 sur 178 136**. La fréquence est presque identique avant ce filtre. Les libertés explorées à ce stade ne rendent donc pas la combinaison ordinaire.

Les seuils sont tirés des figures observées. Les mesures suivantes sont des fréquences dans des ensembles finis, conditionnelles à des choix exploratoires. Elles ne constituent pas une nouvelle p-value globale du [papier de 2013](https://arxiv.org/pdf/1303.6739#page=11).

## 1. Les quatre catégories

| Catégorie | Ce que les calculs permettent de dire |
|---|---|
| 1. Ordre biologique connu | La structure des familles de codons suffit à reproduire les transformations 8, 4 et 4 de Rumer. Conserver en plus le nombre de codons de chaque acide aminé fixe trois des sept égalités. Cette dernière condition est forte et reprend des données observées. |
| 2. Régularité biologique à découvrir | L’hypothèse d’une faible variation de masse entre codons voisins ne rend pas le signal conjoint plus fréquent sous les deux filtres élargis. Aucune nouvelle loi biologique crédible n’émerge de cet essai. |
| 3. Liberté de recherche | Notre construction des quatre sommes de 228 protons passe d’environ 1 sur 4 680 à 1 sur 8 quand le moteur choisit ses groupes, sa valeur et sa grandeur. L’effet est beaucoup plus faible pour la figure 5b si l’on exige autant de symétrie. |
| 4. Singularité résiduelle | Dans les deux modèles élargis, l’ordre de grandeur est de 17,5 bits de surprise descriptive pour le couple arithmétique et idéogramme. Le seuil pondéré strict ne laisse que 1 402 possibilités, dont une seule réussit. |

Ces catégories se recouvrent. On ne peut pas attribuer à chacune un pourcentage additif de la p-value. Le choix du modèle biologique change lui-même l’avantage que procurent les libertés de recherche.

## 2. Une construction trouvée sur le code réel

Partons d’une règle simple. À chaque position d’un codon, autorisons deux des quatre bases. Chaque triplet de paires définit huit codons. Parmi les 216 groupes possibles, quatre groupes disjoints couvrent exactement la moitié des 64 codons et donnent le même total de protons des chaînes latérales.

| Bases possibles aux positions 1 · 2 · 3 | Acides aminés, une lettre par codon | Addition | Total |
|---|---|---|---:|
| TG · TG · TG | FLCWVVGG | 49 + 33 + 25 + 69 + 25 + 25 + 1 + 1 | 228 |
| TG · AC · TC | SSYYAADD | 17 + 17 + 57 + 57 + 9 + 9 + 31 + 31 | 228 |
| AG · AC · AG | TTKKAAEE | 25 + 25 + 41 + 41 + 9 + 9 + 39 + 39 | 228 |
| CG · TG · AC | LLRRVVGG | 33 + 33 + 55 + 55 + 25 + 25 + 1 + 1 | 228 |

Cette configuration n’utilise ni proline ni arrêt. Les trois différences entre les quatre totaux sont linéairement indépendantes dans le modèle de permutation. Le choix des paires et du nombre 228 est rétrospectif. La règle des groupes est uniforme, mais il n’y a pas de raison indépendante de préférer précisément ces quatre triplets.

Le moteur examine 419 441 quadruplets admissibles, soit 134 473 après regroupement des compositions équivalentes. Chaque quadruplet doit avoir quatre compositions distinctes en acides aminés et aucun codon commun. Chaque code vote au plus une fois.

| Choix accordés à tous les codes, filtre tMS élargi | Succès sur 2 850 168 | Fréquence |
|---|---:|---:|
| Ces quatre groupes et 228 protons | 609 | 0,0214 % |
| Ces quatre groupes et une somme commune quelconque en protons | 888 | 0,0312 % |
| Quatre groupes au choix et 228 protons | 54 574 | 1,91 % |
| Quatre groupes et somme commune au choix, en protons | 245 349 | 8,61 % |
| Même règle, choix commun entre nucléons, protons ou neutrons | 355 979 | 12,49 % |

Les deuxième et troisième lignes sont deux variantes alternatives. Le rapport entre la dernière et la première vaut environ 585. Le phénomène se maintient avec MS élargi (11,49 %), tMS strict (16,05 %) et MS strict (9,79 %). Cette expérience illustre la sélection a posteriori avec notre propre exemple. Elle ne réfute pas les autres figures du papier.

## 3. Mesurer l’élégance au lieu de choisir la première réussite

### Un critère de symétrie

Dans la [figure 5b](https://arxiv.org/pdf/1303.6739#page=5), les 36 codons possédant deux bases identiques sont répartis en 12 paquets de trois. On forme trois groupes de six codons, chacun composé de deux paquets. Les groupes doivent être disjoints et le reste de 18 codons doit avoir la même somme que les trois groupes réunis.

Pour chaque découpage, nous comptons les permutations simultanées des noms des bases et des positions qui conservent les trois groupes, quitte à les permuter. Cela donne 24 × 6 = 144 transformations, identité comprise. Le score mesure la symétrie du **découpage**. Il ne mesure ni la beauté subjective, ni la plausibilité physique, ni le caractère frappant des chiffres. On conserve pour chaque code son meilleur score parmi toutes les solutions.

Le découpage publié a un score de **8**. Seulement 120 des 13 860 découpages atteignent au moins 8 avant même de calculer les masses. Le maximum géométrique est 24. Sur le code réel, parmi les 13 860 découpages, les trois grandeurs et les deux manières de former les paquets, la recherche ne retourne **qu’une solution** satisfaisant la structure arithmétique complète. C’est celle des auteurs. Son optimalité dans cette famille découle de son unicité.

### Distribution des meilleures symétries

La première colonne fixe le motif 333 et 999 en nucléons parmi les 522 547 200 codes. La seconde porte sur le sous-ensemble tMS élargi. Dans celle-ci la somme commune est libre, la grandeur est commune aux trois groupes et on peut former les paquets avec la base répétée ou la base isolée. Les deux colonnes n’ont donc ni le même dénominateur ni le même périmètre.

| Score maximal | 333 et 999, sans filtre de polarité | Recherche élargie, tMS élargi |
|---:|---:|---:|
| Aucune solution | 522 530 768 | 2 836 713 |
| 1 | 13 244 | 8 932 |
| 2 | 2 588 | 3 176 |
| 3 | 0 | 42 |
| 4 | 264 | 647 |
| 6 | 48 | 321 |
| **8, score publié** | **288** | **309** |
| 12 | 0 | 22 |
| 24 | 0 | 6 |

**Révision du premier résultat.** Sur les 16 432 codes atteignant 333 et 999, seuls 288 égalent la symétrie de la figure et aucun ne la dépasse. Les 288 réussissaient déjà avec le découpage original. Le facteur 57 précédemment obtenu pour la seule arithmétique tombe donc à 1 à symétrie au moins égale. Cette conclusion dépend explicitement du critère de symétrie choisi.

À filtre tMS élargi constant, la recherche élargie donne 337 codes au moins aussi symétriques, dont 28 meilleurs. En gardant la valeur 333, les nucléons et les paquets d’origine, on en a 170. Le rapport est de 1,98. Cette comparaison porte sur la figure locale, que les auteurs excluent du score arithmétique principal de l’annexe B.

### Un témoin plus symétrique

Sur le code fictif ci-dessous, prenons les codons dont la base isolée est C ou G. Regroupons-les d’après la position de cette base. En comptant les neutrons des chaînes latérales, les trois positions donnent successivement **72 + 69, 71 + 70, 72 + 69**. Les 18 codons dont la base isolée est A ou T donnent **423**.

**141 + 141 + 141 = 423**, avec un score de symétrie de 24 sur le découpage. Ce témoin atteint le maximum géométrique avec une règle courte. Il n’a pas les chiffres répétés 333 et 999. Il appartient au modèle pondéré élargi, pas au seuil strict.

~~~text
CCLLRRRRHH**FF*WLLLLPPPPDDEESSSSIIIMAAAAYYNNRRSSVVVVTTTTQQKKGGGG
~~~

Chaque chaîne de 64 caractères de ce document donne les acides aminés selon l’ordre T, C, A, G à chaque position, troisième position variant le plus vite. Les astérisques marquent les arrêts.

## 4. L’arithmétique et les symétries prises ensemble

### Deux scores calculés sur les mêmes codes

**Arithmétique.** Les trois recherches emboîtées comportent 33, 81 puis 192 contrastes. On part des quatre familles de figures et de leurs variantes. On ajoute des partitions binaires sur une ou deux positions du codon, puis des partitions utilisant des classes différentes et le « ou exclusif ». On compare les chaînes entre elles ou avec les squelettes de leurs groupes. Les contrastes constants et les doublons de signe sont écartés. Le score est le rang des égalités exactes après retrait des directions constantes par classe de dégénérescence. L’indépendance linéaire n’implique aucune indépendance statistique.

Le moteur choisit la meilleure grandeur unique entre nucléons, protons et neutrons. Le code standard atteint respectivement 4, 1 et 1 pour les 192 contrastes. Notre catalogue contient les quatre contrastes publiés encore variables, ce qui favorise le code standard. Il diffère du catalogue de 160 balances de l’article. Ce balayage complète les [périmètres P0 à P5](PERIMETRES.md), qui imposaient une égalité dans chacune de quatre familles.

**Idéogramme.** On reprend la disposition de la figure 7a. Pour chaque code, on rattache TGA à la série TGY, puis on range les séries par dégénérescence et masse nominale croissante dans chaque classe. Le classement reste fondé sur les nucléons, même si le meilleur score arithmétique utilise une autre grandeur. Sur chaque chaîne on teste le miroir et le décalage d’une demi-longueur, avec identité ou substitution uniforme des bases par paires. Chaque opération rapporte la longueur pour une symétrie exacte, ou la moitié pour une identité en projection binaire. On crédite une seule fois chaque opération. On enlève un tiers de longueur par ambiguïté et on divise par deux si une chaîne ne présente aucune symétrie. Les deux ordres des ex æquo sont examinés. Le seuil réel est 34⅔, arrondi à 35 dans l’article.

Cette reconstruction donne le score publié pour le code réel. Le traitement des égalités et des projections est explicité dans le programme. Nous n’avons pas reproduit les neuf constructions de l’annexe B ni toutes les pondérations possibles. Le test conjoint compte directement les codes dépassant les deux seuils, sans multiplication de probabilités.

### Distribution du meilleur rang, modèle tMS élargi

| Rang | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Nucléons imposés | 2 259 985 | 521 392 | 63 757 | 4 779 | 249 | 6 | 0 |
| Meilleure des trois grandeurs | 934 323 | 1 479 237 | 381 105 | 50 631 | 4 602 | 257 | 13 |

Parmi les 2 850 168 codes, 4 872 atteignent au moins le rang 4, dont 270 le dépassent. En imposant les nucléons, 255 atteignent au moins 4. Dans ce dernier cas la recherche sur les 33 contrastes initiaux donnait seulement 4 succès. La définition des égalités admissibles compte donc autant que le choix de la grandeur.

### Fréquences conjointes et sensibilité biologique

Les ensembles comprennent tous le standard. La première ligne conserve déjà les groupes synonymes, les arrêts et le nombre de codons de chaque acide aminé. Les seuils MS et tMS limitent le changement de polarité lors d’une substitution de base, avec des poids uniformes ou dépendant de la position et du type de substitution. Le seuil strict est le coût observé du code réel. Le seuil élargi ajoute un écart-type de l’ensemble initial. [Détails et sources du filtre](NOTES.md#deuxième-expérience--robustesse-aux-changements-de-polarité).

| Témoins | Effectif | Idéogramme seul | Idéogramme et rang ≥ 4, nucléons | Idéogramme et rang ≥ 4, meilleure grandeur | Même couple avec figure 5b élargie de symétrie ≥ 8 |
|---|---:|---:|---:|---:|---:|
| Sans filtre de polarité | 522 547 200 | 891 584 | 42 | 2 973 | 2 |
| tMS élargi | 2 850 168 | 10 691 | 2 | 16 | 2 |
| MS élargi | 10 040 514 | 25 328 | 2 | 53 | 2 |
| tMS strict | 1 402 | 19 | 1 | 1 | 1 |
| MS strict | 155 786 | 255 | 1 | 1 | 1 |

Pour le couple principal, les trois premiers ensembles donnent respectivement 1 sur 175 764, 1 sur 178 136 et 1 sur 189 444. Le filtre de polarité élargi n’explique donc pratiquement rien de plus à ce stade. Le tMS strict donne 1 sur 1 402 et le MS strict 1 sur 155 786. Dans les deux cas, le standard est seul à franchir les seuils. La fréquence ne pouvait descendre en dessous de l’inverse de l’effectif puisque les seuils sont définis sur le standard lui-même.

Les deux solutions de la dernière colonne se distinguent seulement par l’échange glutamine/lysine, de masse nominale identique. Ce test supplémentaire utilise une figure choisie après observation et dont une partie recoupe l’arithmétique. Il ne fournit pas une nouvelle preuve indépendante.

**Contrôles de sensibilité.** En fixant un seul ordre pour les ex æquo, le nombre de succès conjoints passe de 16 à 15 sous tMS élargi et de 53 à 48 sous MS élargi. Si l’on exige des miroirs sur les quatre chaînes, dont deux au moins en alphabet complet, à la place du score pondéré, il reste respectivement 13 et 23 codes.

### Un témoin concurrent pour l’ensemble

Le code suivant, retenu dans tMS élargi, atteint le rang 4 en neutrons et un score graphique de 38⅔. Il se déduit du standard par deux cycles de trois acides aminés, G → P → V → G et N → H → K → N.

~~~text
FFLLSSSSYY**CC*WLLLLVVVVKKQQRRRRIIIMTTTTHHNNSSRRGGGGAAAADDEEPPPP
~~~

Deux des égalités utilisent la même règle. Sur les séries contractées, comparer les deux premières bases, selon qu’elles relèvent de la même classe ou de deux classes différentes. Avec TC contre AG, on trouve **326 = 326**. Avec TA contre CG, on retrouve **326 = 326**. Avec TG contre AC, les séries dont les deux bases sont dans TG équilibrent celles dont les deux sont dans AC, **167 = 167**. Enfin, sur les 36 codons à deux bases identiques, la base isolée appartient à TA ou à CG et donne **461 = 461**.

Ce témoin égale le rang du code réel et dépasse son score graphique. Il ne réalise pas toute la construction publiée. Les égalités ont été sélectionnées parmi 192 et la symétrie graphique repose toujours sur le classement par nucléons. La liberté d’associer deux grandeurs différentes est donc incluse dans cette comparaison.

## 5. Peut-on retrouver un réglage optimal ?

Sur le code réel, nous avons testé 41 conventions. Le point de départ conserve la proline à 42 nucléons de chaîne et 73 de squelette. Les 40 autres transfèrent formellement un nucléon dans l’un ou l’autre sens pour un seul des 20 acides aminés. Les molécules gardent leur masse totale. L’annexe D conserve sa propre convention physique. Ces variantes sont des tests de sensibilité, certaines n’ont aucune justification chimique.

| Nombre des sept égalités satisfaites | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Conventions | 11 | 19 | 7 | 3 | 0 | 0 | 1 |

**Le transfert appliqué par les auteurs à la proline est l’unique optimum de ce domaine.** Sans lui, seules les égalités 7b et D1 subsistent. La même opération donne à tous les squelettes la masse de 74. Cette motivation structurelle suffit pour envisager la convention sans rechercher 41 variantes. De plus, les sept cibles sont précisément les égalités rapportées avec cette convention. On a donc identifié un optimum conditionnel, sans démontrer que les auteurs aient parcouru ce domaine ou employé un optimiseur.

## 6. Quelle part est biologiquement expliquée ?

**Catégorie 1.** Sous la règle de classement des familles décrite par [Lagerkvist et discutée dans RNA](https://rnajournal.cshlp.org/content/14/7/1264.full.html), la structure de Rumer est automatique. Dans le produit publié, 0,017 correspond à 5,88 bits sur 45,25. Supprimer ce seul facteur en laissant les autres inchangés donnerait 1,41 × 10⁻¹². C’est une illustration comptable. Conditionner sur la structure des familles modifie aussi les autres distributions.

Dans notre ensemble plus restreint, 6b, 7b et D1 sont invariantes. Les sommes de 6b et D1 dépendent des effectifs par acide aminé et des positions d’arrêt. Pour 7b, toutes les séries non quadruples d’une même classe de dégénérescence contribuent en nombre constant. Ces invariances sont démontrées dans le modèle. Cela ne prouve pas que l’évolution imposait ces effectifs exacts. **Trois égalités sur sept automatiques ne représentent pas 43 % de la surprise expliquée.**

**Catégorie 2.** Nous avons testé à titre exploratoire une hypothèse supplémentaire. Parmi les codes déjà sélectionnés pour leur robustesse en polarité, on conserve ceux où la variation quadratique de masse nominale entre codons voisins est au plus celle du standard. Ce filtre emploie la masse des molécules entières et les mêmes pondérations que le filtre considéré. Il partage donc des variables avec le signal étudié. Il ne sert pas de validation indépendante.

| Filtre plus contrainte de masse | Effectif | Succès arithmétique et idéogramme | Fréquence |
|---|---:|---:|---:|
| tMS élargi | 1 030 165 | 4 | 1 sur 257 541 |
| MS élargi | 2 285 903 | 4 | 1 sur 571 476 |
| tMS strict | 592 | 1 | 1 sur 592 |
| MS strict | 45 949 | 1 | 1 sur 45 949 |

Aucune réduction robuste de la surprise n’apparaît. La catégorie 2 reste ouverte. Aucune régularité biologique nouvelle n’est revendiquée.

## 7. Verdict et prochaine expérience

Le résultat le plus défavorable au papier est la capacité à produire des motifs impressionnants et des contre-exemples concurrentiels. Le résultat le plus favorable est la persistance d’une rareté conjointe dans deux familles de témoins élargies. Notre propre motif de 228 illustre à quel point une présentation sélective peut masquer une recherche très permissive.

Dans le même univers sans filtre de polarité, deux codes réussissent les sept égalités fixées et notre test graphique. En ouvrant l’arithmétique à 192 contrastes et trois grandeurs, on passe à 2 973 codes, soit un facteur 1 486,5 ou 10,54 bits de surprise en moins. Cette comparaison interne est calculable. Il serait injustifié de soustraire ces bits aux 45,25 bits publiés, qui se rapportent à un autre test.

Notre résultat central demeure éloigné d’une fréquence de 5 %. À titre de repère, avec 16 succès sur 2 850 168, il faudrait environ 9 138 recherches indépendantes de même fréquence pour atteindre 5 % de chances d’obtenir au moins un succès. Ce chiffre ne décrit ni le nombre réel d’essais ni le nombre de protéines qu’il faudrait explorer.

**Priorité suivante.** La souplesse graphique reste la moins bien explorée. Définir un ensemble de classements et de constructions graphiques avant de les évaluer, reconstruire autant que possible les neuf idéogrammes de l’annexe B, publier aussi les configurations sans résultat et calibrer la sélection du meilleur couple sur chaque témoin. Refaire l’exercice à complexité égale et sans utiliser les quatre familles publiées comme filtre d’entrée. L’élargissement à d’autres objets biologiques viendrait ensuite.

## Reproduire et vérifier

Lancer les commandes suivantes depuis le dossier du projet après les [expériences initiales](NOTES.md). Python 3.12, NumPy 2.0.2 et Numba 0.60 ont été utilisés. Les fichiers de permutations mis en cache occupent environ 270 Mo. Ils sont régénérés automatiquement au besoin.

~~~powershell
python analysis/temoins.py
python analysis/elegance.py
python analysis/moteur.py
python analysis/ideogrammes.py
python analysis/boites.py
python analysis/synthese.py
python analysis/check_synthese.py
~~~

Les calculs sont exhaustifs dans les univers annoncés. Le dénombrement global exploite la séparation entre les permutations affectant les chaînes courtes et longues, puis revérifie les 891 584 codes sélectionnés. Les deux chemins de calcul retrouvent les mêmes intersections sous les quatre filtres. Un contrôle direct parcourt les 419 441 quadruplets sur 20 codes pour les trois grandeurs. Les deux témoins cités et l’unicité du découpage réel sont vérifiés séparément.

[Quatre groupes de huit](../../output/boites.json) · [Symétries](../../output/elegance.json) · [Rangs](../../output/rangs.json) · [Idéogrammes](../../output/ideogrammes.json) · [Intersections et conventions](../../output/synthese.json)
