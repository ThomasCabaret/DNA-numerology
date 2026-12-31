"""Fiche autonome des chaînes recalculées et de leurs scores."""
from pathlib import Path
import json
root=Path('output')
cases=json.loads((root/'verification_grille.json').read_text())
info=[
 ('tMS0','Le code standard','4 égalités indépendantes en nucléons','IV face à III, II, I','Le total brut reste à 40. Une ambiguïté passe de la bande de 16 lettres à celle de 8. La pénalité baisse de 16/3 à 8/3.'),
 ('tMS248878','Un témoin qui dépasse les deux seuils','5 égalités indépendantes en protons','II face à IV, III, I','Les deux premières chaînes sont des palindromes. Cette coupure est une hypothèse de notre reconstruction. Le témoin échoue au critère local supplémentaire de la figure 5b.'),
 ('tMS801917','Un témoin à grandeur commune','4 égalités indépendantes en protons','Deuxième base dans TG ou dans AC','La dernière chaîne est binaire par construction. Sa symétrie rapporte la moitié des points. Les protons servent aussi bien aux sommes qu’au classement.'),
 ('MS1603616','Un témoin du modèle non pondéré','5 égalités indépendantes en neutrons','Deuxième base dans TG ou dans AC','Cet exemple franchit le seuil strict du modèle MS. La comparaison porte sur les scores numériques, sans jugement sur la viabilité du code.')
]
def panel(s,tag):
    total,bands=s
    txt=f'<section><h3>{tag}<strong>{total/6:.2f}</strong></h3>'
    raw=0
    for b in bands:
        txt+='<div class="band">'
        for line,value in zip(b['strings'],b['points']):
            raw+=value
            letters=''.join(f'<b class="{c}">{c}</b>' for c in line)
            txt+=f'<div class="line"><span>{letters}</span><em>{value}</em></div>'
        txt+=f'<small>{len(line)} lettres · {b["ties"]} ex æquo</small></div>'
    return txt+f'<footer>Somme brute {raw} points</footer></section>'
html='''<!doctype html><html lang="fr"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Les symétries du code</title><style>
*{box-sizing:border-box}body{max-width:980px;margin:32px auto;padding:0 16px;font:16px/1.5 system-ui;background:#f6f5ee;color:#173832}h1{font:normal clamp(38px,5vw,56px) Georgia;margin:12px 0}article{border-top:1px solid #8a9e97;padding:18px 0}h2{font:normal 28px Georgia;margin:0}p{max-width:86ch}div.grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:16px}section{border:1px solid #cdddd4;border-radius:10px;background:white;padding:14px;min-width:0}h3,.line{display:flex;align-items:center;justify-content:space-between;margin:4px 0;gap:4px}h3{font-size:15px}strong{font:26px Georgia;color:#0c6158}small,footer{font-size:13px;color:#46605b}span{display:flex;flex:1;min-width:0}b{width:6.25%;text-align:center;font:600 clamp(12px,1.7vw,17px)/1.9 monospace}b+b{border-left:1px solid white}b:nth-child(odd){border-radius:3px}em{font:16px monospace;text-align:right;width:1.6em}.band{margin:10px auto}.A{background:#ffdfa9}.C{background:#c9e6f4}.G{background:#dcd4f8}.T{background:#b4e9ce}code{overflow-wrap:anywhere}summary{cursor:pointer;color:#115e58}article>small{font-weight:bold;letter-spacing:1px} @media(max-width:820px){div.grid{grid-template-columns:1fr}b{font-size:15px}} @media print{article{break-inside:avoid}*{print-color-adjust:exact}}</style>
<main><small>CODE GÉNÉTIQUE &nbsp; / &nbsp; G0 À G4</small><h1>Que vaut une symétrie ?</h1>
<p>Chaque bande aligne des séries de codons. Les lignes montrent leurs premières et deuxièmes bases. À droite, les points obtenus par miroir et translation. Les témoins fictifs sont choisis parmi les réussites du moteur.</p>
<details><summary>Lire le score</summary><p>Une symétrie complète rapporte la longueur de la chaîne. Une chaîne binaire ou une symétrie réduite à deux classes de lettres rapporte la moitié. Chaque ex æquo coûte un tiers de la longueur de la bande. Si une ligne ne présente aucune symétrie, le score final est divisé par deux. La note décimale affichée est arrondie.</p></details><br>'''
for no,(k,title,ar,plan,note) in enumerate(info):
    c=cases[k]
    unit=['Nucléons','Protons','Neutrons'][c['unit']]
    html+=f'<article><small>0{no+1} · {k}</small><h2>{title}</h2><p>{ar}. {plan} dans la meilleure disposition affichée.</p><div class="grid">'+panel(c['old'],'G0 · Nucléons')+panel(c['best'],f'G4 · {unit}')+'</div>'
    html+=f'<p>{note}</p><details><summary>Voir les 64 affectations</summary><code>{c["code"]}</code><p>Ordre T, C, A, G à chaque position, troisième position variant le plus vite. Un astérisque désigne un arrêt.</p></details></article>'
html+='</main></html>'
(root/'symetries.html').write_text(html,encoding='utf8')
