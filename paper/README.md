# Editing the paper

The main file is [genetic-code-audit.tex](genetic-code-audit.tex). It includes one file per section. The front-page map and both worked diagrams use TikZ, so all visual elements remain editable. Change fonts, page furniture, colours and callouts in [design.tex](design.tex).

Run from the root of the repository.

~~~sh
python paper/numbers.py --check
tectonic --keep-logs -o output/pdf paper/genetic-code-audit.tex
~~~

The [compiled paper](../output/pdf/genetic-code-audit.pdf) is tracked. Logs stay local. Keep each section readable as a spread of ideas on one page. If a section grows, allow another page and review the resulting breaks.

## Updating the evidence

1. Review the changed result files under `output/`. The number exporter consumes saved results only.
2. Run `python paper/numbers.py` and inspect the diff of [numbers.tex](numbers.tex). Do not edit the generated macros directly.
3. Review derived factors, rounded percentages, examples and conclusions in the prose by hand. The count check does not validate those statements.
4. Compile again and inspect each page. With Poppler, use `pdftoppm -scale-to 1400 -png output/pdf/genetic-code-audit.pdf tmp/pdfs/page` after creating the temporary directory.

The draft distinguishes the 2013 aggregate test, the 2017 generator and our own conditional experiments. Keep the denominator and the acceptance rule with every result.
