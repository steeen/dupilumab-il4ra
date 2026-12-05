# Dupilumab / IL-4Rα — interface-analyse en calibratie van structuurvoorspelling

Waar bindt dupilumab op IL-4Rα, overlapt dat met de plek waar IL-4 zelf bindt,
en hoe goed vinden structuurvoorspellers die interface terug?

Alles is gerekend op publieke data. Eén script reproduceert elk getal in dit
document.

```
python scripts/run_analysis.py
```

Vereist alleen Python met NumPy. De mmCIF- en PDB-lezers zitten in `scripts/`,
zonder verdere afhankelijkheden.

## Resultaten

### 1. Het epitoop, en de overlap met de cytokinebindingsplaats

Contact = elk paar zware atomen binnen 4.0 Å.

| | residuen | bereik |
|---|---|---|
| epitoop van dupilumab (6WGL) | 12 | 38–72 |
| IL-4-bindingsplaats (1IAR) | 14 | 13–183 |
| overlap | 6 | 41–72 |

Overlap: PHE41, LEU43, ASP67, VAL69, ALA71, ASP72 —
43% van de IL-4-plaats,
50% van het epitoop.

Dit is sterische, competitieve blokkade, geen allosterie. Beslissend is wélke
residuen: in 1IAR vormt Asp72 een zoutbrug met Arg88 van IL-4 op 2,87 Å en Asp67
een met Arg85 op 2,91 Å. Het Fab dekt beide af. De perifere kant van de
bindingsplaats (Tyr13, Tyr127, His131) blijft vrij, en dat blijkt niet nodig.

### 2. AlphaFold 3 op het complex

Drie ketens tegelijk voorspeld via AlphaFold Server, daarna hetzelfde
contactcriterium toegepast.

| maat | waarde |
|---|---|
| recall tegen het kristalepitoop | 100% (12/12) |
| precisie | 75% (12/16) |
| extra voorspelde residuen | LEU39, None64, None65, None74 |
| ipTM (totaal) | 0.8 |
| ipTM keten A–B (het Fab zelf) | 0.89 |
| ipTM keten A–C (zware keten op receptor) | 0.69 |
| ipTM keten B–C (lichte keten op receptor) | 0.66 |
| botsingen | 0.0 |

Geen enkel contactresidu gemist. De vier valse positieven liggen alle vier direct
naast echte contacten, dus de voorspelde interface is iets ruimer, niet verkeerd
geplaatst.

Het interessantste staat in de ketenparen: het model is veel zekerder van hoe het
Fab intern in elkaar zit (0.89) dan van waar het op de
receptor landt (0.66–0.69).
De globale ipTM van 0.8 middelt dat verschil weg. Kijk naar
`chain_pair_iptm`, niet naar de kop boven de viewer.

**De templates verraadden het antwoord niet.** De sjablonen die de server
gebruikte waren 1IAR, 5E4E, 6OEL en 3BPL voor de receptorketen en 7KQY, 7JWB,
7CZU, 6ZQK en 4HJJ voor de Fab-ketens. 6WGL zelf zat er niet bij. Dat maakt het
resultaat sterker dan het lijkt — al staat 6WGL sinds 2020 in de PDB en dus in de
trainingsdata, zodat dit geen blinde test is.

### 3. Het monomeer is een opgelost probleem

Het AlphaFold DB-model van IL-4Rα tegen de kristalketen, 177 CA-paren:

| | RMSD (Å) | gem. pLDDT |
|---|---|---|
| heel ectodomein | 1.66 | 94.6 |
| de 12 epitoopresiduen | 1.35 | 91.0 |
| overige residuen | 1.68 | — |

De receptorvouwing klopt, ook op de plek waar het antilichaam bindt. Wat
overblijft is het complex.

## Nummering

Residunummers zijn die van het matuure eiwit. UniProt P24394 telt
25 hoger — precies de lengte van het signaalpeptide.
De twee kristalstructuren zijn onderling consistent:
176 van de
178 gedeelde residunummers dragen
hetzelfde aminozuur. Alleen positie 1 (Met tegenover Phe, een constructverschil)
en positie 182 wijken af. Die controle gaat vóór elke vergelijking.

## Indeling

```
data/pdb/                 6WGL (Fab + receptor), 1IAR (IL-4 + receptor)
data/alphafold_db/        AlphaFold DB-model van IL-4Rα, volledige lengte
data/alphafold_server/    AlphaFold 3-voorspelling van het complex, model 0
inputs/                   sequenties als FASTA en als Boltz-invoer
scripts/                  mmCIF/PDB-lezers, contactberekening, analysescript
notebooks/                Boltz draaien in Colab en vergelijken
results/                  tabel per residu en summary.json met alle getallen
```

## Kanttekeningen

**Crystal Kappa.** 6WGL is gekristalliseerd met een aangepast constant domein van
de lichte keten, een hulpmiddel om Fabs beter te laten kristalliseren. De
variabele domeinen zijn die van dupilumab; het CL-domein wijkt af van het
wildtype. Voor de interface maakt dat niets uit, voor een vergelijking van het
hele Fab wel.

**His-tags.** De ketens A en C dragen C-terminale His-tags uit het
kristallisatieconstruct. Die hangen in het voorspelde model als sliertjes met lage
pLDDT. Constructartefact, geen bevinding.

**Geen blinde test.** Zie hierboven. Voor een echte test is een
antilichaam-antigeencomplex nodig dat ná de trainingscutoff is gedeponeerd.

## Licenties

De code (`scripts/`, `notebooks/`) en de afgeleide tabellen in `results/` staan
onder de MIT-licentie, zie `LICENSE`. De data in `data/` valt daar niet onder en
behoudt de voorwaarden van de oorspronkelijke bron, zie `NOTICE.md`. De
AlphaFold Server-output in `data/alphafold_server/` is uitsluitend voor
niet-commercieel gebruik en mag niet in docking- of screeningsoftware worden
gebruikt.

## Achtergrond

Het volledige dossier en het bredere landschapsdocument staan in `docs/README.md`.

## Disclaimer

De code, scripts en analyse in deze repository zijn geschreven door Claude
(een AI-assistent van Anthropic), in samenwerking met en onder review van de
auteur. De getallen zijn volledig reproduceerbaar via `scripts/run_analysis.py`
op de meegeleverde publieke data.

Dit is een onafhankelijk onderzoeks- en oefenproject. Het is niet geaffilieerd
met, geautoriseerd door of geëndosseerd door Sanofi of Regeneron. "Dupilumab"
(Dupixent®) wordt uitsluitend ter identificatie genoemd. Alle data komt uit
publieke bronnen (zie `NOTICE.md`).

Niets in deze repository is medisch, klinisch of farmaceutisch advies. Het werk
is niet peer-reviewed.
