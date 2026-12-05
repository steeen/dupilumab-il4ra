# Herkomst en gebruiksvoorwaarden van de data

## data/pdb/
6WGL en 1IAR, opgehaald van RCSB PDB (files.rcsb.org). PDB-data staan in het
publieke domein (CC0).

## data/alphafold_db/
AF-P24394-F1-model_v6.pdb, van de AlphaFold Protein Structure Database (EMBL-EBI).
Verspreid onder CC BY 4.0.

## data/alphafold_server/  — LET OP
Deze bestanden zijn Output van Google DeepMind's AlphaFold Server en zijn
onderworpen aan de AlphaFold Server Output Terms of Use, meegeleverd als
`data/alphafold_server/terms_of_use.md` en te vinden op
https://alphafoldserver.com/output-terms

De belangrijkste beperkingen, kort samengevat (de volledige tekst geldt):

- uitsluitend niet-commercieel gebruik; niet namens of ten behoeve van een
  commerciele organisatie;
- niet te gebruiken in een geautomatiseerd systeem dat binding of interactie
  met liganden of peptiden voorspelt, zoals docking- of screeningsoftware;
- niet om machine-learningmodellen voor biomoleculaire structuurvoorspelling
  mee te trainen;
- bij verspreiding moet duidelijk vermeld worden dat de Output onder deze
  voorwaarden valt.

Wie deze repository doorgeeft, geeft deze notitie en `terms_of_use.md` mee.
Wie het werk in commerciele context wil voortzetten, verwijdert de map
`data/alphafold_server/` en draait de voorspelling opnieuw met Boltz, dat
onder een vrijere licentie staat.

## De rest
Scripts, notebook en afgeleide tabellen in `results/` zijn met de hand
geschreven of eruit berekend, en vrij te gebruiken.
