# Du motif publié au périmètre de recherche

*Projet de section pour le papier de réponse · [Retour aux éléments de synthèse](ELEMENTS_DE_REPONSE.md)*

**Savoir reproduire une anomalie une fois sa construction connue ne suffit pas à estimer la probabilité d’en découvrir une.** Pour estimer cette seconde probabilité, il faut préciser quelles autres constructions auraient également été retenues et comment le résultat présenté a été choisi parmi elles.

Dans leur [annexe B](https://arxiv.org/pdf/1303.6739#page=11), shCherbak et Makukov discutent le risque de fouille des données et décrivent plusieurs familles de motifs testées sur des codes simulés. Ils indiquent aussi que les transformations de Rumer ont guidé leur recherche. Ces indications laissent ouvertes plusieurs questions. Quelles variantes ont été écartées ? Quels critères ont été ajustés au fil des découvertes ? À quel moment les auteurs ont-ils estimé avoir trouvé une construction satisfaisante ?

## Deux périmètres à distinguer

Le **périmètre interne** comprend les choix possibles pour un objet donné. Sur le code génétique, on peut par exemple modifier la grandeur comptée ou le regroupement des codons.

Le **périmètre externe** comprend les objets qui auraient pu donner lieu à la même revendication de singularité. Une recherche portant dès le départ sur le code génétique et une exploration de nombreuses structures du vivant peuvent aboutir au même article sur le code génétique. Le seul résultat publié ne permet pas de départager ces scénarios. Même un programme de recherche complet pour l’objet retenu pourrait ne documenter qu’une partie de l’exploration.

## Six périmètres internes emboîtés

Nous maintenons l’objet fixe et élargissons progressivement les règles admissibles. Chaque niveau conserve les possibilités du précédent. Ces niveaux décrivent notre analyse de sensibilité. Ils ne prétendent pas reconstituer les étapes historiques de la recherche des auteurs.

| Niveau | Choix autorisés |
|---|---|
| **P0** | Reprendre les nucléons et les regroupements des figures 5a, 5b, 8a et 8b. |
| **P1** | Choisir entre nucléons, protons et neutrons, avec une seule grandeur pour les quatre égalités. |
| **P2** | Permuter les quatre lettres désignant les bases dans les règles de regroupement, en appliquant la même permutation partout. |
| **P3** | Choisir une permutation différente pour chaque égalité. |
| **P4** | Choisir également la grandeur comptée pour chaque égalité. |
| **P5** | Faire varier les positions ou les rôles des bases, par exemple en regroupant les codons selon la base isolée ou la base répétée. |

Pour chaque niveau, nous comptons la proportion de codes qui satisfont les quatre égalités par au moins une construction autorisée. Un code qui réussit de cent manières compte une seule fois. Cette procédure tient compte du recouvrement entre recherches.

Dans le modèle élargi de robustesse pondérée aux erreurs de traduction, sur 2 850 168 codes, quatre réussissent à chacun des niveaux P0 à P3, vingt à P4 et soixante-treize à P5. Dans le modèle strict correspondant, les deux mêmes codes réussissent aux six niveaux. **L’effet de la liberté exploratoire dépend donc des contraintes biologiques conservées.** Ces fréquences restent conditionnelles au choix des quatre familles d’égalités. Elles ne donnent pas la p-value globale de l’article.

## L’élégance comme critère de sélection

Si une exploration produit de nombreux motifs, on peut retenir celui dont la construction paraît la plus simple, la plus symétrique ou la plus cohérente. Comparer ce motif à la première réussite d’une simulation désavantagerait les témoins. C’est aussi une limite de notre premier démonstrateur, qui conserve un seul découpage par code sans en optimiser l’élégance.

**Il faut comparer le meilleur résultat observé à la distribution des meilleurs résultats obtenus sur les témoins**, avec les mêmes possibilités de recherche, le même critère de sélection et la même règle d’arrêt. On pourrait, par exemple, comparer les résultats à nombre égal de conventions, d’exceptions et de changements de grandeur. Si plusieurs définitions de l’élégance sont essayées avant d’en retenir une, ce choix doit lui aussi être reproduit sur les témoins.

Une telle analyse permet de déterminer quelles libertés suffisent à rendre le résultat ordinaire et sous quelles contraintes il reste singulier. Elle ne permet pas, à elle seule, d’attribuer aux auteurs des essais non documentés ou une intention de les dissimuler.

---

[Méthode et contrôles](NOTES.md) · [Dénombrements par périmètre](../../output/perimetre.json) · [Programme de recherche](../../analysis/perimetre.py)
