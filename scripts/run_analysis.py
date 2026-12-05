#!/usr/bin/env python3
"""Reproduceert de volledige analyse. Draai vanuit de hoofdmap van de repository:

    python scripts/run_analysis.py

Schrijft alles naar results/.
"""
import json, os, sys, csv
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from structure_io import read_cif, read_pdb, sequence, AA3
from interface import contacts, compare, CUTOFF

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = lambda *p: os.path.join(ROOT, *p)
os.makedirs(D('results'), exist_ok=True)

# ---------- 1. epitoop van dupilumab op IL-4Ralpha, uit 6WGL ----------
xtal = read_cif(D('data/pdb/6WGL.cif'))
epitoop = contacts(xtal['C'], xtal['A'] + xtal['B'])

# ---------- 2. IL-4 bindingsplaats op dezelfde receptor, uit 1IAR ----------
il4c = read_cif(D('data/pdb/1IAR.cif'))
il4_site = contacts(il4c['B'], il4c['A'])

# nummering van beide kristalstructuren vergelijken
_, m6 = sequence(xtal['C'])
_, m1 = sequence(il4c['B'])
gedeeld = sorted(set(m6) & set(m1))
gelijk = sum(1 for n in gedeeld if m6[n] == m1[n])

overlap = sorted(set(epitoop) & set(il4_site))

# ---------- 3. zoutbruggen in de overlap ----------
bruggen = []
B = np.array([a[2] for a in il4c['B']]); A = np.array([a[2] for a in il4c['A']])
dist = np.linalg.norm(B[:, None, :] - A[None, :, :], axis=2)
for i, (rb, nb, _) in enumerate(il4c['B']):
    if rb not in overlap:
        continue
    j = int(dist[i].argmin())
    ra, na, _ = il4c['A'][j]
    bruggen.append((f'{nb}{rb}', f'{na}{ra}', round(float(dist[i, j]), 2)))
beste = {}
for r, l, d in bruggen:
    beste[(r, l)] = min(beste.get((r, l), 99), d)

# ---------- 4. AlphaFold Server-voorspelling van het complex ----------
pred = read_cif(D('data/alphafold_server/fold_dupilumab_fab_il4ra_6wgl_model_0.cif'))
lengtes = {k: len(sequence(v)[1]) for k, v in pred.items()}
rec = [k for k, n in lengtes.items() if n == 218][0]
fab = [a for k, v in pred.items() if k != rec for a in v]
pred_ep = contacts(pred[rec], fab)
vgl = compare(pred_ep, epitoop)
conf = json.load(open(D('data/alphafold_server',
                        'fold_dupilumab_fab_il4ra_6wgl_summary_confidences_0.json')))

# ---------- 5. AlphaFold DB-monomeer tegen de kristalketen ----------
af = read_pdb(D('data/alphafold_db/AF-P24394-F1-model_v6.pdb'))
af_seq = ''.join(AA3.get(af[n]['name'], 'X') for n in sorted(af))
x_seq, x_map = sequence(xtal['C'])
nums = sorted(x_map)
offset = (af_seq.find(x_seq[5:35]) + 1) - nums[5]

# CA-atomen apart ophalen uit de ruwe rijen
from structure_io import atom_site
xca = {}
for r in atom_site(D('data/pdb/6WGL.cif')):
    if r['group_PDB'] == 'ATOM' and r['auth_asym_id'] == 'C' and r['label_atom_id'] == 'CA':
        if r.get('label_alt_id', '.') in ('.', 'A'):
            xca[int(r['auth_seq_id'])] = np.array(
                [float(r['Cartn_x']), float(r['Cartn_y']), float(r['Cartn_z'])])

paren = [(n, xca[n], np.array(af[n + offset]['atoms']['CA']))
         for n in sorted(xca)
         if (n + offset) in af and 'CA' in af[n + offset]['atoms']
         and AA3.get(af[n + offset]['name'], 'X') == AA3.get(x_map[n], 'Z')]
P = np.array([p[1] for p in paren]); Q = np.array([p[2] for p in paren])
Pc, Qc = P - P.mean(0), Q - Q.mean(0)
V, S, Wt = np.linalg.svd(Pc.T @ Qc)
Rot = V @ np.diag([1, 1, np.sign(np.linalg.det(V @ Wt))]) @ Wt
dev = np.linalg.norm(Pc - Qc @ Rot.T, axis=1)
idx = {n: k for k, (n, _, _) in enumerate(paren)}
ep_idx = [idx[n] for n in epitoop if n in idx]
rest_idx = [k for k in range(len(paren)) if k not in ep_idx]
rmsd = lambda a: float(np.sqrt((dev[a] ** 2).mean()))
plddt = lambda ns: float(np.mean([af[n + offset]['bfactor'] for n in ns]))

# ---------- wegschrijven ----------
with open(D('results/il4ra_interface_residues.csv'), 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['residu_matuur', 'residu_uniprot_P24394', 'aminozuur',
                'epitoop_6WGL', 'il4_site_1IAR', 'overlap', 'voorspeld_af3'])
    for n in sorted(set(epitoop) | set(il4_site) | set(pred_ep)):
        aa = epitoop.get(n) or il4_site.get(n) or pred_ep.get(n)
        w.writerow([n, n + 25, aa, int(n in epitoop), int(n in il4_site),
                    int(n in overlap), int(n in pred_ep)])

samenvatting = {
    'cutoff_angstrom': CUTOFF,
    'epitoop_6WGL': {str(k): v for k, v in epitoop.items()},
    'il4_site_1IAR': {str(k): v for k, v in il4_site.items()},
    'overlap': overlap,
    'overlap_fractie_van_il4_site': round(len(overlap) / len(il4_site), 3),
    'overlap_fractie_van_epitoop': round(len(overlap) / len(epitoop), 3),
    'contactparen_in_overlap': [{'receptor': r, 'il4': l, 'afstand_A': d}
                                for (r, l), d in sorted(beste.items(), key=lambda kv: kv[1])],
    'nummering_check': {'gedeelde_residunummers': len(gedeeld), 'identiek': gelijk},
    'af3_complex': {'ketenlengtes': lengtes, 'receptorketen': rec,
                    'voorspeld_epitoop': sorted(pred_ep),
                    'recall': round(vgl['recall'], 3), 'precisie': round(vgl['precision'], 3),
                    'gemist': vgl['gemist'], 'extra': vgl['extra'],
                    'confidences': conf},
    'af_db_monomeer': {'offset_naar_uniprot': offset, 'ca_paren': len(paren),
                       'rmsd_totaal_A': round(rmsd(slice(None)), 2),
                       'rmsd_epitoop_A': round(rmsd(ep_idx), 2),
                       'rmsd_overig_A': round(rmsd(rest_idx), 2),
                       'plddt_totaal': round(plddt(list(idx)), 1),
                       'plddt_epitoop': round(plddt([n for n in epitoop if n in idx]), 1)},
}
json.dump(samenvatting, open(D('results/summary.json'), 'w'), indent=2, ensure_ascii=False)

print(f"epitoop 6WGL      : {len(epitoop)} residuen {sorted(epitoop)}")
print(f"IL-4 site 1IAR    : {len(il4_site)} residuen {sorted(il4_site)}")
print(f"overlap           : {len(overlap)} residuen {overlap}")
print(f"nummering         : {gelijk}/{len(gedeeld)} residunummers identiek")
print(f"AF3 recall        : {vgl['recall']:.0%}  precisie {vgl['precision']:.0%}")
print(f"AF3 extra         : {vgl['extra']}")
print(f"AF3 ipTM          : {conf['iptm']}  (A-C {conf['chain_pair_iptm'][0][2]}, "
      f"B-C {conf['chain_pair_iptm'][1][2]}, A-B {conf['chain_pair_iptm'][0][1]})")
print(f"AFDB monomeer     : RMSD {rmsd(slice(None)):.2f} A over {len(paren)} CA")
print("geschreven: results/il4ra_interface_residues.csv, results/summary.json")
