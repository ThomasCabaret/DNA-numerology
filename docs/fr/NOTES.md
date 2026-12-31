# Trois fois 333 — audit exploratoire

**[Dernier bilan — pourquoi TGA ressort parmi 1 240 changements](BILAN_EUPLOTIDE.md)** · [Audit du programme de 2017](AUDIT_2017.md)

[Bilan graphique et sélection entre huit analyses](BILAN_GRAPHIQUE.md) · [Comparaison visuelle des idéogrammes](../../output/symetries.html)

[Premier bilan expérimental](BILAN.md) · Les résultats ci-dessous suivent l’ordre des expériences. Le premier bilan met à jour l’interprétation du facteur 57 après contrôle de la symétrie des découpages.

**Pour le papier de réponse** — [Éléments de synthèse et quatre catégories](ELEMENTS_DE_REPONSE.md) · [Périmètres P0 à P5 et sélection du motif le plus élégant](PERIMETRES.md)

[Ouvrir l’explorateur autonome](../../output/explorateur.html) · [Dénombrements](../../output/exact.json) · [Simulations](../../output/resultats.json)

## Question

Dans la figure 5b de [shCherbak et Makukov, 2013](https://arxiv.org/pdf/1303.6739#page=5), les 36 codons comportant exactement deux bases identiques se répartissent en deux moitiés de 999 nucléons. Une moitié se scinde en trois groupes de six codons à 333 nucléons. Quelle est la fréquence de cette configuration quand on change les affectations du code génétique et la liberté de découpage ?

Le calcul conserve la [table standard NCBI 1](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG1) comme référence. On reprend les masses entières des chaînes latérales des auteurs, avec leur convention pour la proline (41) et les arrêts (0). Il s'agit de comptages de nucléons, pas de masses moléculaires moyennes.

## Dénombrement exact

Les trois arrêts restent en place. Chaque acide aminé est échangé en bloc avec un autre de même dégénérescence. Par exemple, les six codons de la leucine restent ensemble et peuvent recevoir la sérine ou l’arginine. Les classes de 1, 2, 3, 4 et 6 codons contiennent respectivement 2, 9, 1, 5 et 3 acides aminés. Les 2! × 9! × 1! × 5! × 3! = 522 547 200 affectations ont le même poids. Le code standard en fait partie. Le modèle conditionne fortement la recherche sur le code observé. Il ne donne aucune probabilité de viabilité biologique.

Le programme sépare les 9! permutations de la classe à deux codons des 1 440 autres possibilités. Il additionne leurs contributions par recherche de sommes complémentaires exactes. Seuls 2 108 160 codes atteignent le total nécessaire de 1 998. Pour chacun il teste les groupes de six codons.

On forme 12 paquets de 3 codons en fixant la base répétée et la position de la base isolée. Par exemple, A_A comprend ATA, ACA et AGA. Chaque groupe de six est une paire de paquets. Les groupes doivent être disjoints. Un code ne compte qu’une fois par ligne.

| Critère | Codes | Fréquence |
|---|---:|---:|
| Trois groupes de 333 selon la figure 5b, reste libre | 8 640 | 1 sur 60 480 |
| Même découpage, reste de 999 | 288 | 1 sur 1 814 400 |
| Même forme, 18 variantes, reste de 999 | 288 | 1 sur 1 814 400 |
| Trois paires disjointes au choix, reste de 999 | 16 432 | 1 sur 31 801 environ |

Le cas d'origine prend les deux paquets à A adjacents, les deux à G adjacents et les deux palindromes A_A et G_G. Les 18 variantes choisissent deux bases parmi quatre puis une position commune parmi trois. Le dernier test autorise C(12,6) × 15 = 13 860 découpages. Le gain de fréquence atteint 57,06 (5,83 bits), loin d’un facteur 13 860. Les recherches se recouvrent et certains regroupements sont moins simples à décrire. Le rapport est propre à ce motif et à ce modèle.

Les 16 432 codes incluent le standard. La glutamine et la lysine ayant la même masse, ils donnent 8 216 cartes de masses distinctes. Un témoin est conservé par code, en privilégiant le découpage original puis la première solution dans l'ordre des combinaisons. Les exemples affichés emploient 217 découpages distincts. L’explorateur tire uniquement parmi ces réussites.

## Sept égalités fixées à partir des figures

Les valeurs ci-dessous sont celles du code standard. Le test exige l’égalité des deux membres, même si la valeur commune change.

| Figure | Valeur | Comparaison | Nombre exact de codes |
|---|---:|---|---:|
| 5a | 703 | Deux moitiés des codons à trois bases identiques ou toutes différentes | 293 760 |
| 5b | 999 | Base répétée pyrimidique ou purique | 954 432 |
| 6b | 10 212 | Toutes les chaînes décomposées et les squelettes hors T | 522 547 200 |
| 7b | 1 110 | Chaînes et squelettes des séries de taille inférieure à quatre | 522 547 200 |
| 8a | 814 | Chaînes et squelettes des séries commençant par T ou C | 1 935 360 |
| 8b | 654 | Séries commençant par T ou G et séries avec A ou C au centre | 2 833 920 |
| D1 | 3 412 | Peptide circulaire avec proline naturelle et chaînes ionisées | 522 547 200 |

Les sommes globales pondérées par le nombre de codons restent inchangées en 6b et D1. En 7b, chaque acide aminé d’une même classe fournit le même nombre de séries non quadruples. Ces trois égalités sont donc automatiques sous ce conditionnement. Leur maintien ne prouve pas que l’évolution les impose.

Quatre affectations satisfont les sept égalités simultanément, soit 1 sur 130 636 800. Elles correspondent aux échanges indépendants Cys/Phe et Gln/Lys à partir du standard. Multiplier les fréquences marginales des quatre égalités variables donnerait 2,06 × 10⁻¹¹ au lieu de 7,65 × 10⁻⁹. Ce constat illustre la dépendance dans notre modèle. Les auteurs ont simulé un score arithmétique agrégé. Ils ne multiplient pas ces sept fréquences.

La partition de Rumer est conservée par construction dans les deux familles de témoins. Le script retrouve 8, 4 et 4 en appliquant la [règle de dégénérescence des doublets](https://rnajournal.cshlp.org/content/14/7/1264.full.html). Il vérifie les symétries indiquées sur les quatre chaînes de la figure 7a dans l’ordre publié et retrouve 34⅔, arrondi à 35. Il ne recalcule pas la distribution des neuf idéogrammes.

## Recherche exploratoire et simulations

Deux séries indépendantes de 200 000 tirages avec remise conservent les codons synonymes et les arrêts. Le premier modèle permute librement les 20 étiquettes, le second conserve aussi la dégénérescence. Les fréquences ci-dessous sont des estimations. Les lignes autorisent les sommes 111, 222, …, 999. La dernière impose aussi un reste de trois chiffres identiques égal à trois fois la somme commune. Cette dernière condition est plus large que le test exact ciblé sur 333.

| Au moins une occurrence par code | Permutation libre | Même dégénérescence |
|---|---:|---:|
| Deux groupes disjoints de six, même somme à trois chiffres identiques | 7 356 | 14 966 |
| Trois groupes disjoints de six, même somme à trois chiffres identiques | 232 | 1 139 |
| Deux groupes disjoints de même taille, de 6 à 18 par pas de 3 | 83 399 | 88 304 |
| Trois groupes de six avec reste égal au total des trois | 0 | 6 |

Zéro observation ne signifie pas impossibilité. Les tests exploratoires ont été construits après lecture des figures. Les choix de modèles, de paquets et de critères sont les nôtres.

## Portée

Le produit publié vaut bien 1,5 × 10⁻⁸ × 9,4 × 10⁻⁵ × 0,017 = 2,397 × 10⁻¹⁴. Sa validité statistique n'est pas établie par cette vérification. La figure 5b est une illustration particulièrement parlante mais l’annexe B écarte explicitement le triple 333 du score et n’exige aucune écriture décimale particulière. **Le facteur 57 ne corrige donc pas leur p-value.** Leurs 160 balances candidates, leurs filtres, les neuf idéogrammes et la probabilité jointe des trois familles de scores restent à reconstruire. Les quatre codes ci-dessus répondent à une question distincte, celle de sept égalités spécifiques observées après coup. L'[étude ultérieure des auteurs](https://arxiv.org/pdf/1707.03382) examine d’autres modèles pour les symétries et mérite une analyse séparée.

## Reproduction depuis la racine du dossier

Environnement testé avec Python 3.12 et NumPy 2.0.2. Aucun accès réseau requis pour les calculs.

~~~powershell
python analysis/audit.py -n 200000 --seed 201303
python analysis/exact.py
python analysis/verify.py
python analysis/build.py
~~~

Le fichier output/temoins.json donne la permutation dans l’ordre GASPVTCILNDQKEMHFRYW, puis les trois indices de paires parmi les combinaisons de deux paquets, numérotées à partir de zéro. Les paquets suivent l’ordre T, C, A, G puis les positions 1, 2, 3. Le contrôle facultatif python analysis/check_browser.py utilise Playwright et Edge.

## Deuxième expérience — robustesse aux changements de polarité

[Résultats exacts](../../output/robustesse.json) · [Programme](../../analysis/robustesse.py) · Relancer avec `python analysis/robustesse.py` après la production des fichiers de dénombrement.

**Objectif.** Les quatre solutions précédentes sont-elles également exceptionnelles parmi les codes robustes à certaines erreurs ? Les égalités et les modèles ont été choisis après examen du code réel. Ces dénombrements exploratoires donnent des fréquences conditionnelles. Ils ne constituent pas un test de confirmation indépendant.

### Méthode

On conserve les mêmes 522 547 200 codes. Pour chaque paire de codons voisins différant par une base et sans arrêt, on calcule le carré de la différence de polar requirement (PR) des acides aminés correspondants. On moyenne les 263 paires non orientées, y compris les paires synonymes, avec deux jeux de poids. Un coût plus faible indique un changement moyen moindre de cette propriété.

* MS donne le même poids à toutes les paires, selon le principe de [Haig et Hurst, 1991](https://pubmed.ncbi.nlm.nih.gov/1960738/).
* tMS pondère les transitions par 1, 0,5 et 1 selon la position et les transversions par 0,5, 0,1 et 1. Les valeurs PR et les poids proviennent des [tableaux 1 et 2 de Geyer et Madany Mamlouk, 2018](https://peerj.com/articles/4825.pdf#page=3).

Le seuil strict conserve les codes de coût inférieur ou égal au coût standard. Le seuil élargi ajoute au coût standard un écart-type de l'ensemble des codes étudiés. Cette seconde règle s'inspire de l'annexe B de 2013. L'univers des codes étant différent, elle ne reproduit pas le filtre des auteurs. Les coûts standard sont 5,1936 pour MS et 2,6283 pour tMS. Les écarts-types valent respectivement 0,7501 et 1,0324.

Le calcul exhaustif décompose le coût quadratique en deux contributions et leur terme croisé. Un second calcul direct des 263 différences vérifie les coûts de tous les codes retenus aux seuils stricts. Les sept égalités et les motifs de la figure 5b sont alors recomptés sur ces codes et comparés au filtrage des listes de solutions de la première expérience.

### Résultats

Chaque ligne inclut le standard. Les colonnes de motifs dénombrent des événements pouvant se recouvrir. La colonne 5b élargie inclut le découpage original et conserve les valeurs 333 et 999.

| Filtre | Codes retenus | Sept égalités fixées | 5b originale | 5b élargie |
|---|---:|---:|---:|---:|
| Aucun filtre de polarité | 522 547 200 | 4 | 288 | 16 432 |
| MS + un écart-type | 10 040 514 | 4 | 146 | 925 |
| MS strict | 155 786 | 2 | 2 | 2 |
| tMS + un écart-type | 2 850 168 | 4 | 170 | 857 |
| tMS strict | 1 402 | 2 | 3 | 3 |

* Les sept égalités se retrouvent dans un code sur 130 636 800 sans filtre, un sur 712 542 sous tMS élargi, un sur 701 sous tMS strict. Dans les deux filtres stricts les solutions sont le code réel et l'échange Cys/Phe. Ces deux acides aminés ont des PR proches (4,8 et 5,0) malgré des masses de chaînes différentes (47 et 91). L'échange n'affecte aucun des quatre contrastes arithmétiques encore variables. Ces deux solutions restent donc très proches.
* Les variantes de découpage font passer la fréquence de la figure 5b complète d'un facteur 57,06 sans filtre à 5,04 sous tMS élargi et 1 aux seuils stricts. L'effet de la sélection des motifs dépend du modèle biologique. Les facteurs de correction ne peuvent pas être transportés tels quels d'un modèle à l'autre.
* Si l'on accepte trois groupes disjoints de six dont la somme commune s'écrit avec trois chiffres identiques, sans condition sur le reste, on obtient 38 codes sur 1 402 sous tMS strict et 2 869 sur 155 786 sous MS strict. Cette définition est plus permissive que la configuration complète.
* Une fréquence conditionnelle plus élevée peut venir du rétrécissement du dénominateur autour du code réel. Le seuil strict utilise la performance observée du standard, lequel satisfait déjà les motifs. Une association avec la robustesse ne prouve aucun mécanisme évolutif. Le test ne modélise ni l'histoire du code ni sa viabilité globale.

### Règle pour la suite

Séparer les contraintes motivées par la littérature avant le test des hypothèses suggérées par les résultats. Pour une nouvelle hypothèse biologique, préciser le mécanisme proposé, prédire une propriété distincte des motifs ayant servi à la formuler et rechercher une validation indépendante. Présenter les résultats avec et sans cette hypothèse. Documenter également les tests qui ne réduisent pas la singularité. Le prochain enjeu est de comparer le meilleur ensemble de motifs obtenu en appliquant exactement la même procédure de recherche au code standard et à chaque témoin.

## Troisième expérience — mesurer le périmètre à objet constant

[Calcul](../../analysis/perimetre.py) · [Dénombrements et exemples](../../output/perimetre.json) · [Contrôle direct](../../analysis/check_perimetre.py)

**Ce qu'on mesure.** On conserve la correspondance entre codons et acides aminés comme objet. On cherche une égalité dans chacune des quatre familles issues des figures 5a, 5b, 8a et 8b. Ce sont les quatre égalités encore variables dans notre univers conditionnel à la dégénérescence. Les trois égalités automatiques en nucléons sont mises de côté pour toutes les grandeurs. Le test élargi porte donc sur quatre égalités. Il ne demande pas que les sept égalités soient vérifiées avec une autre grandeur.

**Grandeurs.** Les nucléons sont la grandeur des auteurs. Les protons et les neutrons sont deux alternatives. On utilise les [formules des acides aminés](https://www.chem.uwec.edu/Chem453_F12/Pages/Readings/amino_acids.pdf) avec ¹²C, ¹H, ¹⁴N, ¹⁶O et ³²S et un squelette C₂H₄NO₂ (74 nucléons, 39 protons et 35 neutrons), proline incluse selon la convention des auteurs. Chaque formule retrouve exactement la masse entière de référence. Ces trois grandeurs sont liées par addition.

**Règles.** Les lignes sont cumulatives. Pour chaque code, on ne compte qu'un succès dès qu'au moins une combinaison autorisée réussit les quatre égalités. Le standard figure dans les quatre colonnes. Les deux seuils de chaque mesure sont emboîtés. Il ne faut pas additionner les colonnes.

| Périmètre | tMS strict | tMS élargi | MS strict | MS élargi |
|---|---:|---:|---:|---:|
| Codes admissibles | 1 402 | 2 850 168 | 155 786 | 10 040 514 |
| **P0** — Nucléons et groupes originaux | 2 | 4 | 2 | 4 |
| **P1** — Choix d'une grandeur commune | 2 | 4 | 2 | 4 |
| **P2** — Même permutation des quatre lettres dans les critères de groupement | 2 | 4 | 2 | 4 |
| **P3** — Permutation propre à chaque critère | 2 | 4 | 2 | 4 |
| **P4** — Grandeur propre à chaque critère | 2 | 20 | 2 | 56 |
| **P5** — Positions et rôles des bases variables | 2 | 73 | 3 | 308 |

Les lettres sont renommées dans les critères de partition, en gardant fixe le code testé. La dernière ligne autorise aussi une permutation des positions dans 5a, le choix de la base répétée ou isolée pour 5b, et l'échange des deux premières positions pour 8a et 8b. Après dédoublonnage des oppositions de signe, le programme distingue respectivement 12, 6, 12 et 3 contrastes. Avec trois grandeurs par contraste cela donne 209 952 combinaisons formelles. Elles ne sont ni indépendantes ni équiprobables. Dans la colonne tMS élargie, le rapport des fréquences vaut seulement 73/4 = 18,25, soit 4,19 bits d'écart. Quand les règles varient d'une égalité à l'autre, la construction perd en unité. Ces variantes sont une analyse de sensibilité, sans présumer que les auteurs auraient retenu des constructions aussi hétérogènes.

**Repère pour changer d'objet.** À fréquence locale f, il faudrait au moins plafond[log(1−q)/log(1−f)] occasions indépendantes et de même fréquence pour avoir au moins q chances d'un succès. Les chiffres ci-dessous reprennent la dernière ligne. Ils incluent l'essai initial.

| Modèle | Fréquence conditionnelle | Surprise descriptive | Pour 5 % | Pour 50 % |
|---|---:|---:|---:|---:|
| tMS strict | 2 / 1 402 | 9,45 bits | 36 | 486 |
| tMS élargi | 73 / 2 850 168 | 15,25 bits | 2 003 | 27 063 |

Ces seuils hypothétiques ne mesurent ni le nombre de recherches historiques ni le nombre de protéines à examiner. Des objets biologiques apparentés partagent une histoire et des contraintes. Il faudrait simuler la sélection du meilleur résultat sur une liste d'objets définie et comparer des scores calibrés pour chacun. Le défaut de documentation du chemin exploratoire ne prouve aucune dissimulation.

**Limite centrale.** Le choix même des quatre familles est inspiré par le résultat publié. La fréquence résiduelle est conditionnelle à ce choix. Elle ne constitue ni une p-value globale du papier ni une estimation de la part de signal que l'évolution ne pourrait expliquer. Le scénario d'une recherche initiale plus large reste non identifiable à partir de ces seules données.

Reproduction après la deuxième expérience avec `python analysis/perimetre.py` puis `python analysis/check_perimetre.py`. Le calcul vérifie pour chaque code l'équivalence entre le premier niveau et les sept égalités initiales. Le contrôle séparé recalcule les exemples enregistrés par addition directe sur les codons.

## À instruire — comment le résultat publié a-t-il été sélectionné ?

L'élégance peut être un critère de sélection supplémentaire. Si une recherche fournit de nombreuses configurations à score comparable, choisir la plus simple à raconter ou la plus symétrique peut produire un écart apparent avec un témoin pris au hasard. La comparaison pertinente porte alors sur les meilleurs résultats des deux recherches, avec le même budget et les mêmes règles de sélection.

### Ce que les textes permettent de reconstruire

* [Article de 2013, pages 3 à 7](https://arxiv.org/pdf/1303.6739#page=3). Les auteurs motivent les grandeurs, évoquent Rumer et Gamow, et renvoient à des travaux de shCherbak de 1988 et 1993. L'assemblage présenté a donc une histoire antérieure à la publication.
* [Annexe B, pages 11 et 12](https://arxiv.org/pdf/1303.6739#page=11). Ils discutent explicitement le risque de fouille des données. Ils indiquent que les transformations de Rumer ont guidé l'extraction, et décrivent les scores et les familles de motifs du test. Ils reconnaissent que d'autres types de motifs sont envisageables. L'argument d'unicité de la reconstruction du code à partir des contraintes retenues ne dénombre pas les autres systèmes de contraintes qu'on aurait pu retenir.
* [Suite de 2017, sections 6 et 7](https://arxiv.org/pdf/1707.03382#page=6). Ils proposent une stratégie générale d'extraction et décrivent des étapes propres au code canonique. Pour déterminer ce qui était prédit, il faudra dater les règles dans les publications antérieures et les comparer aux données alors disponibles.

Ces éléments permettent de reproduire des motifs et de comprendre certaines motivations. Je n'ai pas trouvé dans le texte de 2013 de relevé des variantes écartées, de la chronologie des ajustements du score ou du critère d'arrêt de la découverte. On ne peut en déduire ni l'existence d'un moteur de recherche automatisé pour cette phase, ni une recherche sur d'autres objets biologiques, ni une intention de dissimulation. Un programme retrouvé pourrait documenter une partie de l'exploration. Les versions antérieures et les choix humains entre essais restent pertinents.

### Expérience à mener

1. Reconstituer la chronologie des énoncés. Distinguer les contraintes publiées avant une observation indépendante des justifications formulées après observation.
2. Séparer le périmètre interne (réglages sur un objet) du périmètre externe (choix de l'objet). Pour chaque scénario, fixer puis archiver les règles admissibles, le budget de calcul, les variantes, les échecs et le critère d'arrêt.
3. Définir avant comparaison plusieurs mesures explicites de simplicité, par exemple le nombre de conventions distinctes, d'exceptions et de changements de grandeur. Comparer les meilleurs scores atteignables à complexité égale. Si l'esthétique reste qualitative, soumettre en aveugle des sélections anonymisées à présentation identique.
4. Si plusieurs couples rareté/simplicité sont examinés, reproduire aussi cette sélection sur les témoins. Appliquer le même traitement à notre recherche critique. Les exemples montrés dans le premier explorateur sont les premières solutions trouvées par code. Leur qualité visuelle ne constitue pas un test de la meilleure solution accessible.
