"""Minimale lezers voor mmCIF en PDB, zonder externe afhankelijkheden."""
from collections import defaultdict

AA3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
       'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
       'THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M'}


def atom_site(path):
    """Geeft de _atom_site-rijen van een mmCIF als lijst dicts."""
    rows, cols, in_loop, in_atom = [], [], False, False
    for line in open(path):
        s = line.strip()
        if s.startswith('loop_'):
            in_loop, cols, in_atom = True, [], False
            continue
        if in_loop and s.startswith('_atom_site.'):
            cols.append(s.split('.', 1)[1].split()[0])
            in_atom = True
            continue
        if in_loop and s.startswith('_'):
            continue
        if in_atom:
            if s.startswith('#') or not s:
                in_atom = in_loop = False
                continue
            p = s.split()
            if len(p) == len(cols):
                rows.append(dict(zip(cols, p)))
    return rows


def read_cif(path):
    """chain_id -> [(resnr, resnaam, (x, y, z)), ...] voor het eerste model."""
    out = defaultdict(list)
    rows = atom_site(path)
    m0 = min(r['pdbx_PDB_model_num'] for r in rows)
    for r in rows:
        if r['group_PDB'] != 'ATOM' or r['pdbx_PDB_model_num'] != m0:
            continue
        if r.get('label_alt_id', '.') not in ('.', 'A'):
            continue
        comp = r.get('auth_comp_id', r['label_comp_id'])
        out[r['auth_asym_id']].append((int(r['auth_seq_id']), comp,
            (float(r['Cartn_x']), float(r['Cartn_y']), float(r['Cartn_z']))))
    return dict(out)


def read_pdb(path):
    """resnr -> {'name', 'atoms', 'bfactor'}; bfactor is pLDDT in AlphaFold-modellen."""
    res = {}
    for line in open(path):
        if not line.startswith('ATOM'):
            continue
        if line[16] not in (' ', 'A'):
            continue
        num = int(line[22:26])
        entry = res.setdefault(num, {'name': line[17:20].strip(), 'atoms': {},
                                     'bfactor': float(line[60:66])})
        entry['atoms'][line[12:16].strip()] = (
            float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return res


def sequence(chain):
    """(sequentie, {resnr: resnaam}) voor een keten uit read_cif."""
    seen = {}
    for num, name, _ in chain:
        seen.setdefault(num, name)
    return ''.join(AA3.get(seen[n], 'X') for n in sorted(seen)), seen
