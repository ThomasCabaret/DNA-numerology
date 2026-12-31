# Pourquoi TGA ressort parmi 1 240 changements possibles

[Audit du programme de 2017 et reproduction](AUDIT_2017.md) · [Bilan graphique précédent](BILAN_GRAPHIQUE.md) · [Éléments pour le papier de réponse](ELEMENTS_DE_REPONSE.md)

## Ce que l’on peut conclure

**Réfutation partielle.** Le dessin du code standard obtient 14,06 points avec le programme de 2017. En réaffectant un seul codon, on atteint un maximum unique de **30,49 avec TGA → cystéine**, loin devant les 16,98 de TGA → tryptophane. La position du gagnant découle en partie du barème. La hauteur du score reste remarquable parmi nos témoins.

En laissant à chaque table les mêmes 1 240 choix, **9 tables sur 2 850 168** franchissent les deux seuils de notre modèle pondéré, code réel compris. Les neuf y arrivaient déjà avec la règle fixe. Elles donnent quatre dessins distincts. En imposant les nucléons pour les deux scores, il reste le code réel et une permutation qui donne exactement le même dessin.

Ces fréquences portent sur un test exploratoire combinant notre catalogue arithmétique et le score graphique du [programme de 2017](https://sourceforge.net/projects/gencodegenerator/files/). Le [papier de 2013](https://arxiv.org/pdf/1303.6739) et notre précédent bilan utilisent d’autres critères. Comparer les chiffres comme des corrections successives de la même p-value serait trompeur.

## 1. Une partie de l’optimum est imposée

On remplace la signification d’un codon par une des vingt autres, en conservant les vingt acides aminés et au moins un stop. ATG et TGG sont les seuls représentants de deux acides aminés. Il reste 62 × 20 = 1 240 possibilités. Ce voisinage mathématique inclut des tables qui pourraient être biologiquement irréalisables.

Le dessin rassemble les codons synonymes qui ont les deux mêmes premières lettres. Il conserve le préfixe et la taille de chaque groupe. Ainsi, remplacer TTT ou TTC par une même destination donne exactement le même dessin. **Si un changement est seul à maximiser la note, son codon doit être seul dans son groupe.** Les trois groupes d’un seul codon sont ATG, TGG et TGA. La règle de conservation exclut les deux premiers. Il reste TGA. La preuve vaut aussi pour chaque permutation témoin, car elle conserve les groupes.

Le barème ne garantit ni qu’un maximum soit unique, ni que sa destination soit la cystéine. Sur le code réel, les 1 240 essais donnent seulement 17 notes distinctes à huit décimales. Parmi les vingt destinations possibles de TGA, dix-sept redonnent 14,06 points. La méthionine donne 10,49, le tryptophane 16,98 et la cystéine 30,49. Ces 17 notes ne sont pas un nombre de tests indépendants.

Dans la table standard, TGT et TGC codent déjà la cystéine. Leur adjoindre TGA produit un groupe de trois face à TGG, comme pour les trois codons de l’isoleucine face à ATG. La bande des groupes de quatre garde ses 10,49 points. L’autre bande passe de 3,57 à 20,00. Les auteurs décrivent eux-mêmes la symétrisation dans [l’article de 2017, § 7.2](https://arxiv.org/pdf/1707.03382#page=9).

[Les vingt destinations et la distribution des notes](../../output/voisinage2017.json)

## 2. Combien coûte réellement le choix de la variante ?

Nos permutations échangent les acides aminés de même nombre de codons. Les stops restent en place avant le calcul graphique. La règle fixe rattache TGA à la signification de TGT et TGC dans chaque table, notée TGY. Cette signification peut changer selon la permutation. Une autre règle rattache TGA à TGG. Les [tables de traduction du NCBI](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi) donnent respectivement la cystéine et le tryptophane dans les codes 10 et 4. La table 25 offre aussi la glycine. Dans ce modèle, la signification transportée du groupe GGN reste plus légère que les deux acides aminés à un codon. Elle donne le même ordre de préfixes que le stop.

**Dessin seul, seuil commun de 30,490288…** On compte toutes les permutations, puis celles qui respectent un filtre de robustesse aux erreurs de traduction fondé sur la polarité. MS pondère uniformément les erreurs à une position et tMS utilise les poids de notre [premier bilan](BILAN.md). Les filtres élargis tolèrent un écart-type de plus que le coût du code standard.

| Population | Tables | TGA reste stop | TGA rejoint TGY | TGA rejoint TGG | Au moins une des règles |
|---|---:|---:|---:|---:|---:|
| Même nombre de codons par acide aminé | 522 547 200 | 0 | 268 800 | 35 488 | 280 960 |
| tMS élargi | 2 850 168 | 0 | 11 571 | 470 | 11 858 |
| MS élargi | 10 040 514 | 0 | 15 115 | 934 | 15 712 |
| tMS strict | 1 402 | 0 | 14 | 0 | 14 |
| MS strict | 155 786 | 0 | 437 | 0 | 437 |

Avec TGA stop, le maximum sur les 522 millions de tables est 30,48118, à seulement 0,00911 du seuil. Ce zéro dépend de la précision du barème. Avec la règle TGY, le filtre tMS élargi fait passer la fréquence de **1 sur 1 944 à 1 sur 246**, soit un facteur de 7,9. MS élargi donne un facteur de 2,9. Cela mesure une association avec le filtre. On ne peut pas attribuer une fraction causale du dessin à l’évolution.

**Recherche des 1 240 changements sans condition arithmétique.** Pour mesurer le gain de recherche à coût raisonnable, on tire 100 000 tables sans remise dans chaque population élargie. Chacune a accès à tout le voisinage. La règle fixe est incluse dans cette recherche.

| Échantillon | Règle TGY | Toute destination de TGA | Tous les changements | Gain sur la règle fixe | Médiane du meilleur score | 99ᵉ centile |
|---|---:|---:|---:|---:|---:|---:|
| tMS | 416 | 428 | 435 | +19 | 13,37 | 27,74 |
| MS | 162 | 164 | 166 | +4 | 12,98 | 25,74 |

Dans le premier échantillon, 42 680 optima sont uniques. Seuls 1 503 ont au moins les 13,51 points d’avance du code réel et 342 atteignent aussi son score. Ces deux critères sont liés. L’écart a été examiné après avoir vu le maximum.

[Comptages exacts](../../output/euplotide.json) · [Échantillons et intervalles indicatifs](../../output/controle2017.json)

## 3. Que reste-t-il en exigeant aussi des égalités ?

On conserve le critère du [bilan graphique](BILAN_GRAPHIQUE.md). Il faut quatre égalités linéairement indépendantes dans notre catalogue de 192 contrastes, en utilisant une grandeur commune parmi les nucléons, les protons ou les neutrons. L’arithmétique se calcule sur la table avant modification. Le dessin classe toujours par nucléons, après modification. C’est le découplage que nous testons. Pour compter exactement l’intersection, il suffit d’examiner tous les voisins des tables qui passent déjà le premier seuil.

| Population élargie | Rang arithmétique ≥ 4 | Avec dessin TGY | Avec meilleur des 1 240 dessins | Dont note strictement supérieure | Dont nucléons pour les deux critères |
|---|---:|---:|---:|---:|---:|
| tMS | 4 872 | 9 | 9 | 7 | 2 |
| MS | 21 998 | 19 | 19 | 16 | 2 |

Les résultats conjoints représentent **1 sur 316 685** et **1 sur 528 448**. Ils incluent le standard. Les neuf succès tMS font partie des dix-neuf succès MS. Chaque succès a un seul changement au niveau requis. Il rattache toujours TGA à TGY, soit la cystéine dans quinze des dix-neuf cas MS et la lysine dans quatre. Les deux populations se recouvrent fortement.

Sur les 4 872 tables tMS présélectionnées, 1 861 ont un optimum unique et 1 285 l’obtiennent en rattachant TGA à TGY. La destination est donc fréquente avant même d’exiger un score aussi élevé. Avec les seuls miroirs, le nombre de succès conjoints passe de 9 à 8 et de 19 à 18. Corriger l’indice du centre des chaînes impaires conserve les 9 et les 19.

**Un meilleur dessin existe.** Le témoin tMS 605764 réalise un rang de quatre en neutrons et obtient 36,98 en classant par nucléons. Ses deux lignes inférieures sont des palindromes exacts. Voici une disposition par table, avec un ordre possible pour les masses égales.

~~~text
Code réel après modification       Témoin 605764 après modification
GGTCGACC                           GGTGCACC
GCCCTCTG                           TCCGCCTG

TATATAGACGCTATAT                   TATATAGCCGATATAT
GTAGTAAAAAATGATG                   GTAGTAAAAAATGATG
~~~

Les neuf succès tMS donnent quatre arrangements distincts de préfixes, les dix-neuf MS en donnent dix, en regroupant les ex æquo internes. **Si les deux critères emploient les nucléons, aucun dessin distinct ne subsiste en dehors de celui du code réel.** La seconde table échange glutamine et lysine, toutes deux à 72 nucléons de chaîne latérale dans cette convention. Cela ne prouve aucune unicité dans un autre modèle.

[Tables gagnantes](../../output/selection_locale2017.json) · [Dessins regroupés](../../output/dessins2017.json) · [Variantes du score](../../output/sensibilite2017.json)

## 4. Antériorité et prédiction

La [première page du texte de 1989](https://link.springer.com/content/pdf/10.1007/BF02388896.pdf#page=1), consultable par son extrait indexé, associe déjà TGA à la cystéine et renvoie à [Marshall et coll., 1967](https://doi.org/10.1126/science.155.3764.820). La [notice de l’éditeur](https://link.springer.com/article/10.1007/BF02388896) confirme la référence. L’attribution est donc antérieure à la [démonstration de Meyer et coll. en 1991](https://pubmed.ncbi.nlm.nih.gov/1902568/) de la lecture de trois UGA comme cystéines dans une phéromone d’Euplotes octocarinatus. UGA est l’écriture en ARN de TGA.

En [2017, § 10](https://arxiv.org/pdf/1707.03382#page=11), les auteurs remontent à 1988 et jugent eux-mêmes probablement fortuite l’existence naturelle de cette variante. Nous n’avons pas vérifié le contenu intégral de 1988 ni de 1989. Le texte de 1989 suffit à écarter un choix inspiré par l’observation de 1991. Il ne démontre ni une prédiction indépendante portant sur cet organisme, ni une fixation préalable du barème de 2017.

## 5. Bilan des quatre catégories

1. **Ordre connu.** Conserver la structure et les effectifs du code fixe déjà trois des sept égalités étudiées dans le premier bilan. Le filtre de polarité rend le dessin seul jusqu’à 7,9 fois plus fréquent dans les populations élargies.
2. **Biologie à découvrir.** Aucune nouvelle régularité biologique solide. Le privilège de TGA en cas de maximum unique a une explication mathématique.
3. **Liberté de recherche.** La liberté de modifier un codon apporte peu ici. Le nombre brut de réglages surestime fortement le nombre d’occasions distinctes de gagner.
4. **Résidu.** La combinaison reste rare sous les contraintes choisies. L’exploration porte encore sur un objet et une famille de représentations choisis après observation. La p-value globale reste inconnue.

**Priorité suivante.** Comparer des règles de classement définies indépendamment du dessin et calibrer la sélection entre elles. Le passage du même classement en nucléons à des grandeurs différentes change directement l’existence de concurrents distincts. Cette piste paraît plus informative que d’ajouter d’autres destinations à TGA.
