# Audit du générateur de Makukov et shCherbak

[Résultats sur TGA et le voisinage à un changement](BILAN_EUPLOTIDE.md) · [Article, annexe statistique, pages 14 à 16](https://arxiv.org/pdf/1707.03382#page=14) · [Code public, 6 juin 2017](https://sourceforge.net/projects/gencodegenerator/files/) · [Archive locale](../../references/GenCodeGenerator.tar.bz2)

## Portée de la reproduction

L’article de 2017 donne 30,5 au dessin symétrisé et une fréquence de 6,1 par million pour le test graphique 0 du tableau A3, sur 500 millions de tables. Notre adaptation des fonctions publiques retrouve **30,490288468009**. En générant les structures selon les probabilités du texte, on compte **35 succès sur 5 millions**, soit 7 par million. L’estimation publiée est compatible avec cette expérience.

Ce contrôle porte sur l’ordre de grandeur du dessin seul. Nous ne reproduisons ni les 500 millions de tirages, ni le test conjoint de 2017 sur dix milliards de tables, ni la p-value de 2013. Le générateur publié permet de tester une construction déjà choisie. Il ne documente pas les essais qui ont précédé sa découverte.

## Une inversion de paramètre dans l’exemple

Une famille regroupe les quatre codons qui commencent par les mêmes bases. Elle est dite forte lorsque ces deux bases sont G ou C. Selon le texte, chacune des quatre familles fortes doit rester entière avec probabilité 0,9 avant rejet des tables trop petites.

Dans le [fichier d’exemple](../../references/source2017/main.cpp), les deux appels utilisent `create_block_structure(21, 0.9, 0.1)`. Le [fichier d’en-tête](../../references/source2017/gencodegenerator.h) précise que le deuxième argument règle la probabilité de **division** d’une famille forte. Dans [l’implémentation](../../references/source2017/gencodegenerator.cpp), lignes 26 à 136, celle-ci reste entière si un entier de 0 à 159 dépasse strictement 144. Cela donne **15/160 = 9,375 %**. Passer 0,1 donne 143/160 = 89,375 %.

Le second exemple, commenté, contient aussi deux noms différents pour la variable du seuil. L’archive ne suffit pas à retrouver la commande et les paramètres réellement employés pour le tableau A3. L’écart est certain pour l’exemple fourni. Son attribution aux simulations publiées serait spéculative.

| Générateur | Familles fortes entières sur 4, moyenne | Familles entières sur 16, moyenne | Exactement 8 entières | Succès sur 5 millions | Par million, IC exact à 95 % |
|---|---:|---:|---:|---:|---:|
| Probabilités du texte | 3,595 | 7,937 | 24,26 % | 35 | 7,0 [4,88 – 9,74] |
| Exemple public | 0,375 | 4,750 | 3,65 % | 47 | 9,4 [6,91 – 12,50] |
| Exemple avec deuxième argument à 0,1 | 3,570 | 7,888 | 24,07 % | 46 | 9,2 [6,74 – 12,27] |

Les trois premières colonnes sont calculées exactement après rejet des structures de moins de 21 blocs. On additionne trois variables binomiales indépendantes pour les familles fortes, faibles et mixtes, puis on conditionne sur au plus onze familles entières. Dans le modèle du texte, les probabilités de rester entières sont 0,9, 0,1 et 0,5. Dans l’exemple, elles sont 15/160, 17/160 et 79/160. Le texte donne 10 % de divisions 3+1 parmi les divisions. Le programme utilise respectivement 1/12, 2/12 et 7/81. Nous conservons ces autres différences dans la troisième ligne.

**L’effet sur la structure est massif. L’effet sur la queue extrême est incertain.** En isolant le deuxième argument, on passe de 47 à 46 succès. Le même changement fait passer le nombre de scores d’au moins 20 de 1 599 à 8 063. La distribution intermédiaire est donc très sensible à ce réglage. Nous ne pouvons en déduire une correction multiplicative du résultat publié.

[Résultats des trois modèles](../../output/comparaison2017.json) · [150 lots de 100 000 tirages](../../output/essais2017.txt)

## Trois écarts entre description et calcul

- Le texte évoque des miroirs et quatre dispositions, avec ou sans séparation des familles entières. La fonction `get_score` consultée sépare les deux bandes et examine deux ordres de la bande inférieure. La fonction `analyze_symmetries` accepte aussi les demi-translations. Le code donne des poids différents aux symétries binaires directes et inversées.
- Le texte décrit une pénalité par chaîne. L’implémentation énumère les permutations de masses égales et pénalise le total d’une bande si ce total varie. Pour deux éléments ambigus, elle enlève deux points. Au-delà, elle enlève deux à la puissance du nombre d’éléments concernés.
- Pour une longueur impaire, les comparaisons sautent la lettre du milieu. Le calcul d’entropie saute celle qui la suit, à l’indice entier `L/2 + 1` en numérotation depuis zéro. Corriger ce seul décalage fait passer le standard de 14,06 à 14,98 et laisse le score euplotide inchangé.

Nous avons retenu le programme comme définition opérationnelle. Sur le premier million de tables générées selon les probabilités du texte, sept passent avec le programme, une avec les seuls miroirs et sept avec le centre corrigé. Les effectifs sont trop faibles pour estimer précisément ces différences. Les variantes isolées ne constituent pas une réimplémentation complète du texte. Le [contrôle à structure fixe](../../output/sensibilite2017.json) permet de voir ce que ces deux changements font sur les tables passant notre filtre arithmétique.

Le seuil principal est le score non arrondi à une tolérance de 10⁻⁹ près. Employer littéralement 30,5 exclut la référence et fait passer 35 succès à 33 dans la première ligne. Les deux autres lignes ne changent pas.

## Ce que signifie zéro sur dix milliards

Les auteurs [rapportent](https://arxiv.org/pdf/1707.03382#page=16) zéro réussite avec au moins trois équilibres de nucléons et un dessin au niveau requis, et présentent 10⁻¹⁰ comme borne. Pour des tirages indépendants de même probabilité p, la probabilité d’observer zéro réussite vaut (1 − p)ᴺ. Si p = 10⁻¹⁰ et N = 10¹⁰, cette probabilité vaut encore **36,8 %**. La borne supérieure binomiale unilatérale à 95 % après zéro réussite vaut 1 − 0,05^(1/N), soit **2,996 × 10⁻¹⁰**. Ce calcul ne traite ni la sélection des critères ni la pertinence du modèle nul.

## Reproduction locale

Les scripts réutilisent les bibliothèques Python du projet, SciPy, g++ 13.2 avec OpenMP et les fichiers de témoins et de rangs du [bilan précédent](BILAN_GRAPHIQUE.md). L’archive de domaine public est vérifiée par empreinte avant compilation. L’adaptateur remplace les conteneurs Qt par des conteneurs standard, omet les libellés de symétrie, initialise un générateur par lot et expose les fonctions internes pour les contrôles. Les deux variantes expérimentales sont désactivées par défaut. Les graines valent 170703382 plus le numéro de lot, dont le reste modulo trois désigne la ligne du tableau en partant de zéro. Les intervalles binomiaux sont de Clopper et Pearson. L’affectation des acides aminés utilise `populate_blocks` dans les trois lignes, y compris sa façon de traiter deux blocs supplémentaires dans une même famille.

~~~powershell
python analysis/compile2017.py
.\output\audit2017.exe 50 | Out-File -Encoding ascii output/essais2017.txt
python analysis/bilan2017.py 50
python analysis/euplotide.py
g++ -std=c++17 -O3 -fopenmp analysis/native/bandes2017.cpp -o output/bandes2017.exe
.\output\bandes2017.exe
g++ -std=c++17 -O3 analysis/native/direct2017.cpp -o output/direct2017.exe
python analysis/check2017.py
python analysis/bilan2017.py
g++ -std=c++17 -O3 -fopenmp analysis/native/voisins2017.cpp -o output/voisins2017.exe
python analysis/selection_locale2017.py
python analysis/sensibilite2017.py
python analysis/controle2017.py
python analysis/dessins2017.py
~~~

Pour le dénombrement exact, la note est la somme de deux bandes. La première dépend de la permutation hors doublets. La seconde dépend de la permutation des neuf doublets et de douze affectations des groupes de six et d’un codon. On trie les scores de la seconde bande puis on compte, pour chaque première bande, combien franchissent le seuil. On vérifie les correspondances sur les témoins filtrés et la somme par 4 000 calculs directs.

Pour les 1 240 voisins, le programme mutualise les changements au sein d’une même série et les nouvelles séries d’un seul codon qui occupent le même rang avec les mêmes ex æquo. Le contrôle direct évalue les 1 240 modifications sans mutualisation sur trois tables de chaque ensemble pour le score principal, puis sur deux de chaque ensemble pour chaque variante. Il vérifie également que tous les optima uniques des ensembles présélectionnés portent sur TGA. Le contrôle sans filtre arithmétique utilise la graine 20261231. Les intervalles binomiaux de ce contrôle par sondage ne corrigent pas le tirage sans remise et sont indicatifs.
