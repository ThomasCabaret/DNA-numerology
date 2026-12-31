"""Construit un explorateur hors ligne des résultats de exact.py."""
import json
from pathlib import Path
from audit import AA, STANDARD, MASS, COD, PACKS, SUBSETS, TARGET

root = Path('output')
records = json.loads((root/'temoins.json').read_text())
data = json.loads((root/'exact.json').read_text())
assert len(records)==data['flexible']
assert records[0]==[AA[:-1],*TARGET]
catalogue = dict(aa=AA,code=STANDARD,mass=MASS.tolist(),codons=COD,packets=list(PACKS.values()),
                 pairs=SUBSETS[:66],fixed=TARGET,rows=records)
html=Path('web/explorer.html').read_text(encoding='utf-8-sig')
(root/'explorateur.html').write_text(html.replace('/*DATA*/',json.dumps(catalogue,separators=(',',':'))),encoding='utf8')
