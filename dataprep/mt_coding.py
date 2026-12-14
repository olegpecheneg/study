"""Conservative single-SNV protein consequences on NC_012920.1 (1-based, closed CDS)."""
from hashlib import sha256
from Bio.Data import CodonTable
from Bio.Seq import Seq

REFERENCE_HASH = "f156ff3f65bbcc80c7ebb9936dceb96b1477b4f8f535c4e1dbe7baea225cbc66"
TABLE = CodonTable.unambiguous_dna_by_id[2]
CDS = {
    "MT-ND1": (3307,4262), "MT-ND2": (4470,5511), "MT-CO1": (5904,7445),
    "MT-CO2": (7586,8269), "MT-ATP8": (8366,8572), "MT-ATP6": (8527,9207),
    "MT-CO3": (9207,9990), "MT-ND3": (10059,10404), "MT-ND4L": (10470,10766),
    "MT-ND4": (10760,12137), "MT-ND5": (12337,14148), "MT-ND6": (14149,14673),
    "MT-CYB": (14747,15887)
}


def reference_ok(sequence):
    return sha256(str(sequence).upper().encode()).hexdigest() == REFERENCE_HASH


def orient(sequence, pos, a, b):
    """Orient an unordered allelic pair, never reinterpret an association beta."""
    a, b = str(a).upper(), str(b).upper()
    if not (1 <= pos <= len(sequence)) or a == b or not {a,b} <= set("ACGT"):
        raise ValueError(f"Invalid SNV {pos} {a}/{b}")
    ref = str(sequence[pos-1]).upper()
    if ref not in (a,b):
        raise ValueError(f"Neither allele matches reference at {pos}")
    return ref, b if ref == a else a


def annotate(sequence, pos, ref, alt):
    """Caller must validate the reference once per run. Overlaps require unanimity."""
    if orient(sequence, pos, ref, alt) != (ref, alt):
        raise ValueError(f"Unexpected reference at {pos}")
    effects = []
    for gene,(lo,hi) in CDS.items():
        if not lo <= pos <= hi:
            continue
        reverse = gene == "MT-ND6"
        cds = Seq(str(sequence[lo-1:hi]).upper())
        if reverse:
            cds = cds.reverse_complement()
        offset = hi-pos if reverse else pos-lo
        codon, index = divmod(offset, 3)
        before = str(cds[3*codon:3*codon+3])
        base = str(Seq(alt).complement()) if reverse else alt
        after = before[:index]+base+before[index+1:]
        if len(before)<3:
            effect, amino = "partial_stop", "?"
        elif codon==0:
            effect = "start_retained" if after in TABLE.start_codons else "start_lost"
            amino = "M>M" if effect=="start_retained" else "M>?"
        else:
            aa, bb = [TABLE.forward_table.get(c,"*") for c in (before,after)]
            amino = aa+">"+bb
            if aa=="*":
                effect = "stop_retained" if bb=="*" else "stop_lost"
            elif bb=="*":
                effect = "stop_gained"
            else:
                effect = "synonymous" if aa==bb else "missense"
        effects.append((gene,effect,f"{gene}:{codon+1}:{before}>{after}:{amino}:{effect}"))
    kinds = {e[1] for e in effects}
    category = "outside_CDS" if not kinds else next(iter(kinds)) if len(kinds)==1 else "mixed"
    return dict(consequence=category, coding_genes=";".join(e[0] for e in effects),
                codon_changes=";".join(e[2] for e in effects))
