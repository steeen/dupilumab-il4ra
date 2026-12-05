"""Contactresiduen tussen ketens, op afstand tussen zware atomen."""
import numpy as np

CUTOFF = 4.0


def contacts(target, partners, cutoff=CUTOFF):
    """Residuen van `target` met een atoom binnen `cutoff` van `partners`.

    target, partners: lijsten (resnr, resnaam, (x, y, z)) uit read_cif.
    Geeft {resnr: resnaam}, oplopend.
    """
    P = np.array([a[2] for a in target])
    Q = np.array([a[2] for a in partners])
    d = np.linalg.norm(P[:, None, :] - Q[None, :, :], axis=2).min(axis=1)
    hit = {}
    for (num, name, _), ok in zip(target, d < cutoff):
        if ok:
            hit[num] = name
    return dict(sorted(hit.items()))


def compare(voorspeld, referentie):
    """Recall en precisie van een voorspelde set residunummers."""
    v, k = set(voorspeld), set(referentie)
    tp = v & k
    return {'tp': len(tp),
            'recall': len(tp) / len(k) if k else float('nan'),
            'precision': len(tp) / len(v) if v else float('nan'),
            'gemist': sorted(k - v),
            'extra': sorted(v - k)}
