import json
import os
import time

import pandas as pd

from alignment import build_msa
from conservation import conservation_score, sp_score
from data_retrieval import DATA_DIR, get_family

ALIGN_DIR = os.path.join(DATA_DIR, "alignments")
ORDER = ["human", "mouse", "rat", "bovine", "chicken", "xenopus", "zebrafish", "fruit fly"]


def load_selected():
    with open(os.path.join(DATA_DIR, "selected_proteins.json")) as f:
        return json.load(f)["proteins"]


def get_alignment(gene):
    """Aligned family for one gene. Computed once, then loaded from disk."""
    os.makedirs(ALIGN_DIR, exist_ok=True)
    path = os.path.join(ALIGN_DIR, f"{gene}.json")
    family = get_family(gene)                       # read from the saved UniProt file
    species = [s for s in ORDER if s in family]     # human first = centre
    accessions = [family[s]["accession"] for s in species]

    if os.path.exists(path):
        with open(path) as f:
            saved = json.load(f)
        if saved["accessions"] == accessions:       # same input, so reuse
            return saved

    t0 = time.time()
    aligned = build_msa([family[s]["sequence"] for s in species])
    result = {
        "gene": gene,
        "species": species,
        "accessions": accessions,
        "alignment": aligned,
        "seconds": round(time.time() - t0, 2),
    }
    with open(path, "w") as f:
        json.dump(result, f)
    return result


def conservation_table(genes):
    rows = []
    for g in genes:
        a = get_alignment(g)
        rows.append({
            "gene": g,
            "n_sequences": len(a["alignment"]),
            "alignment_length": len(a["alignment"][0]),
            "sp_score": sp_score(a["alignment"]),
            "conservation": conservation_score(a["alignment"]),
            "seconds": a["seconds"],
        })
        print(rows[-1])
    return pd.DataFrame(rows)


if __name__ == "__main__":
    genes = load_selected()
    table = conservation_table(genes)
    table.to_csv(os.path.join(DATA_DIR, "conservation.csv"), index=False)
    print(table.sort_values("conservation", ascending=False).to_string(index=False))