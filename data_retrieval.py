import json
import os
import time
from datetime import date

import pandas as pd
import requests

STRING_URL = "https://string-db.org/api/json"
CALLER = "secb3103_app"
DATA_DIR = "data"


def retrieve_ppi_string(target_protein, min_score=0.7, species=9606):
    """Human interaction partners of target_protein from STRING,
    combined score >= min_score, highest score first."""
    os.makedirs(DATA_DIR, exist_ok=True)
    cache_file = os.path.join(DATA_DIR, f"string_partners_{target_protein}.json")

    # Use the saved file if it exists (no network needed)
    if os.path.exists(cache_file):
        with open(cache_file) as f:
            saved = json.load(f)
        records = saved["data"]
    else:
        params = {
            "identifiers": target_protein,
            "species": species,
            "required_score": int(min_score * 1000),
            "limit": 500,                 # default is only 10
            "caller_identity": CALLER,
        }
        r = requests.get(f"{STRING_URL}/interaction_partners", params=params, timeout=60)
        r.raise_for_status()
        records = r.json()
        with open(cache_file, "w") as f:
            json.dump({"retrieved": str(date.today()), "data": records}, f)
        time.sleep(1)                     # STRING asks for 1 second between requests

    df = pd.DataFrame(records)
    # stable sort keeps STRING's order for partners with the same score
    df = df.sort_values("score", ascending=False, kind="stable").reset_index(drop=True)
    return df

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"

SPECIES = {
    "human": 9606, "mouse": 10090, "rat": 10116, "bovine": 9913,
    "chicken": 9031, "xenopus": 8355, "zebrafish": 7955, "fruit fly": 7227,
}
TAXON_TO_NAME = {v: k for k, v in SPECIES.items()}


def clean_gene(name):
    """Upper-case, and drop the .L/.S suffix that Xenopus laevis genes can have."""
    name = name.upper()
    for suffix in (".L", ".S"):
        if name.endswith(suffix):
            name = name[:-2]
    return name


def get_family(gene):
    """Reviewed UniProt entries for this gene in the 8 species.
    Returns {species: {accession, gene, length, sequence}}. Cached on disk."""
    os.makedirs(DATA_DIR, exist_ok=True)
    cache_file = os.path.join(DATA_DIR, f"uniprot_{gene}.json")
    if os.path.exists(cache_file):
        with open(cache_file) as f:
            return json.load(f)["data"]

    taxa = " OR ".join(f"organism_id:{t}" for t in SPECIES.values())
    params = {
        "query": f"gene:{gene} AND reviewed:true AND ({taxa})",
        "fields": "accession,gene_primary,organism_id,length,sequence",
        "format": "json",
        "size": 100,
    }
    r = requests.get(UNIPROT_URL, params=params, timeout=60)
    r.raise_for_status()

    family = {}
    for entry in r.json()["results"]:
        genes = entry.get("genes", [])
        primary = genes[0].get("geneName", {}).get("value", "") if genes else ""
        if clean_gene(primary) != gene.upper():
            continue                      # same gene name is required
        species = TAXON_TO_NAME.get(entry["organism"]["taxonId"])
        if species and species not in family:   # keep the first entry per species
            family[species] = {
                "accession": entry["primaryAccession"],
                "gene": primary,
                "length": entry["sequence"]["length"],
                "sequence": entry["sequence"]["value"],
            }

    with open(cache_file, "w") as f:
        json.dump({"retrieved": str(date.today()), "data": family}, f)
    time.sleep(1)
    return family


def select_proteins(seed, partners_df, n_partners=20):
    """Seed + first n_partners partners that pass the Task 1 rules."""
    selected = [seed]
    families = {seed: get_family(seed)}
    for gene in partners_df["preferredName_B"]:
        if gene in families:
            continue
        fam = get_family(gene)
        human = fam.get("human")
        if human is None:
            print(f"skip {gene}: no reviewed human entry")
        elif human["length"] > 1000:
            print(f"skip {gene}: human length {human['length']} > 1000")
        elif len(fam) < 3:
            print(f"skip {gene}: only {len(fam)} species")
        else:
            families[gene] = fam
            selected.append(gene)
            print(f"keep {gene}: {len(fam)} species")
        if len(selected) == n_partners + 1:
            break

    with open(os.path.join(DATA_DIR, "selected_proteins.json"), "w") as f:
        json.dump({"retrieved": str(date.today()), "proteins": selected}, f)
    return selected, families

def retrieve_network(proteins, min_score=0.7, species=9606):
    """All STRING interactions among the given proteins, score >= min_score."""
    os.makedirs(DATA_DIR, exist_ok=True)
    cache_file = os.path.join(DATA_DIR, "string_network.json")

    if os.path.exists(cache_file):
        with open(cache_file) as f:
            records = json.load(f)["data"]
    else:
        params = {
            "identifiers": "\r".join(proteins),   # requests encodes this as %0d
            "species": species,
            "required_score": int(min_score * 1000),
            "caller_identity": CALLER,
        }
        r = requests.get(f"{STRING_URL}/network", params=params, timeout=60)
        r.raise_for_status()
        records = r.json()
        with open(cache_file, "w") as f:
            json.dump({"retrieved": str(date.today()), "data": records}, f)
        time.sleep(1)

    df = pd.DataFrame(records)
    # remove duplicate pairs (A-B and B-A) and self-links
    df = df[df["preferredName_A"] != df["preferredName_B"]]
    pair = df.apply(lambda r: tuple(sorted((r["preferredName_A"], r["preferredName_B"]))), axis=1)
    df = df.assign(pair=pair).drop_duplicates("pair").drop(columns="pair")
    return df.sort_values("score", ascending=False, kind="stable").reset_index(drop=True)

if __name__ == "__main__":
    partners = retrieve_ppi_string("BCL2")
    selected, families = select_proteins("BCL2", partners)
    print(len(selected), selected)
    for g in selected:
        print(g, sorted(families[g].keys()))

    network = retrieve_network(selected)
    print(len(network), "interactions among the 21")
    print(network[["preferredName_A", "preferredName_B", "score"]].head(10))