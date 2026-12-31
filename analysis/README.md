# Reproducing the analyses

Run all commands from the **repository root**. Use CPython 3.12 and install the pinned packages with `python -m pip install -r requirements.txt`. Python files import neighbouring modules from this directory. They read and write `output/` relative to the working directory. Legacy filenames and detailed experimental notes are in French.

## Fast checks on saved results

~~~sh
python analysis/verify.py
python analysis/check_perimetre.py
python paper/numbers.py --check
~~~

These checks validate the groupings, selected examples and manuscript counts without regenerating the large arrays. To regenerate the HTML readers from existing summaries, run `python analysis/build.py` and `python analysis/fiche_graphique.py`. The optional browser check requires Playwright and Microsoft Edge.

## Full reconstruction

The order matters. Later analyses reuse permutation arrays and score grids. Allow several GB of free space for local caches and working memory. Full enumeration and simulation can take considerable time. The compact summaries are already versioned.

**1. Basic counts and nested scopes.** [Model definitions](../docs/fr/NOTES.md) and [P0–P5](../docs/fr/PERIMETRES.md).

~~~sh
python analysis/audit.py -n 200000 --seed 201303
python analysis/exact.py
python analysis/verify.py
python analysis/build.py
python analysis/robustesse.py
python analysis/perimetre.py
python analysis/check_perimetre.py
~~~

**2. Arithmetic search and symmetry controls.** [Experiment report](../docs/fr/BILAN.md).

~~~sh
python analysis/temoins.py
python analysis/elegance.py
python analysis/moteur.py
python analysis/ideogrammes.py
python analysis/boites.py
python analysis/synthese.py
python analysis/check_synthese.py
~~~

**3. Alternative representations.** [Protocol](../docs/fr/PROTOCOLE_GRAPHIQUE.md) and [results](../docs/fr/BILAN_GRAPHIQUE.md).

~~~sh
python analysis/graphique.py
python analysis/bilan_graphique.py
python analysis/rotations.py
python analysis/selection.py
python analysis/orbites.py
python analysis/check_graphique.py
python analysis/fiche_graphique.py
~~~

**4. The 2017 program and single-codon search.** The following commands target PowerShell and g++ 13.2 with OpenMP. The [source notes](../references/README.md) describe the adapter. See the [program audit](../docs/fr/AUDIT_2017.md) and [local search](../docs/fr/BILAN_EUPLOTIDE.md).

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

The first simulation writes 150 batches of 100,000 trials. To use the recorded batches, skip the executable invocation and retain the text file. Parallel execution can change the order of the rows. The analysis sorts them by batch identifier.

## Result index

| Question | Saved result |
| --- | --- |
| Which equalities survive fixed structure? | [Exact counts](../output/exact.json) and [polarity filters](../output/robustesse.json) |
| What changes as the search widens? | [Nested scopes](../output/perimetre.json) and [four groups of 228](../output/boites.json) |
| How do different representations rank? | [Graphics](../output/graphiques.json) and [selection](../output/selection.json) |
| Which generator settings matter? | [Three null distributions](../output/comparaison2017.json) |
| How special is the TGA choice? | [Observed neighbourhood](../output/voisinage2017.json), [sampled controls](../output/controle2017.json) and [joint results](../output/selection_locale2017.json) |

The two robustness populations overlap. Their results should never be pooled as independent replications.
