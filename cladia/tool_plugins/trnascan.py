"""tRNAscan-SE 2: tRNA genes, as gene + tRNA features.

An optional tool: Settings › Tools › Install downloads tRNAscan-SE 2.0.13 (with
Infernal) from bioconda into its own environment (conda.py; lock:
locks/trnascan-2.0.13.lock). All sequences go in one search; a circular one has
its first bases repeated at its end, so a tRNA across the origin is found.
Names follow organelle usage: gene trnL-UAA, product tRNA-Leu, the anticodon and
score in a note. Introns make the tRNA a feature in two parts.
"""
import re

from cladia import engine_api as api

VERSION = "2.0.13"
WRAP = 300  # bases of a circular sequence repeated past its end
MODELS = {"organellar": ("-O", "Organelles (mitochondria and plastids)"),
          "bacterial": ("-B", "Bacterial (plastid tRNAs are bacterial-like)"),
          "general": ("-G", "General (all domains)"),
          "eukaryotic": ("-E", "Eukaryotic nuclear"),
          "archaeal": ("-A", "Archaeal"),
          "vert_mito": ("-M vert", "Vertebrate mitochondria")}
ENGINE = {
    "id": "trnascan", "label": "tRNAscan-SE", "order": 10,
    "blurb": "Find tRNA genes, with organellar, bacterial or general models.",
    "supports": ["annotate.trna"], "optional": True, "lane": "compute", "cores": 4, "jobKind": "trnascan",
    "conda": {"version": VERSION, "spec": "trnascan-se=2.0.13",
              "check": ["bash", "-c", "LC_ALL=C tRNAscan-SE -h 2>&1 | head -5"], "answer": f"tRNAscan-SE {VERSION}"},
    "storage": {"kind": "linux", "environment": "tools", "paths": ["/opt/cladia-conda/envs/trnascan-*"],
                "estimateBytes": 110_000_000},
    "citations": [("tRNAscan-SE", "Chan et al. (2021), Nucleic Acids Research 49:9077",
                   "https://doi.org/10.1093/nar/gkab688"),
                  ("Infernal (used by tRNAscan-SE)", "Nawrocki & Eddy (2013), Bioinformatics 29:2933",
                   "https://doi.org/10.1093/bioinformatics/btt509")],
    "options": [
        {"key": "model", "label": "Search model", "type": "choice", "default": "organellar",
         "choices": [{"value": key, "label": label} for key, (_, label) in MODELS.items()]},
        {"key": "pseudo", "label": "Keep predicted pseudogenes", "type": "bool", "default": False,
         "help": "Models other than organellar mark likely pseudogenes; they are left out unless ticked."},
        {"key": "replace", "label": "Replace the sequences' existing tRNAs", "type": "bool", "default": False,
         "help": "Otherwise tRNAs already annotated stay and only new ones are added."},
    ],
}
AMINO = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
         "His": "H", "Ile": "I", "Ile2": "I", "Leu": "L", "Lys": "K", "Met": "M", "iMet": "M", "fMet": "fM",
         "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "SeC": "U",
         "Pyl": "O", "Sup": "X", "Undet": "X"}
PRODUCT = {"Ile2": "Ile", "iMet": "Met", "fMet": "fMet", "SeC": "Sec", "Sup": "OTHER", "Undet": "Xxx"}


def read_table(text):
    """tRNAscan-SE's -o table: {sequence: [hit]}; a hit has 1-based begin/end
    (begin > end on the minus strand), intron bounds (0 = none), type, anticodon,
    score and note."""
    hits = {}
    for line in text.splitlines():
        fields = [f.strip() for f in line.split("\t")]
        if len(fields) < 9 or not fields[1].isdigit():
            continue  # the three header lines
        begin, end, intron_a, intron_b = (int(fields[k]) for k in (2, 3, 6, 7))
        hits.setdefault(fields[0], []).append({
            "begin": begin, "end": end, "intron": (intron_a, intron_b) if intron_a and intron_b else None,
            "type": fields[4], "anticodon": fields[5].upper(), "score": float(fields[8]),
            "note": fields[9] if len(fields) > 9 else ""})
    return hits


def features(hit, length):
    """A tRNA hit as [gene, tRNA] editor features."""
    kind = hit["type"]
    anticodon = hit["anticodon"].replace("T", "U")
    gene = f"trn{AMINO.get(kind, 'X')}" + (f"-{anticodon}" if re.fullmatch(r"[ACGU]{3}", anticodon) else "")
    product = f"tRNA-{PRODUCT.get(kind, kind)}"
    strand = 1 if hit["begin"] <= hit["end"] else -1
    lo, hi = sorted((hit["begin"], hit["end"]))
    pieces = [(lo, hi)]
    if hit["intron"]:
        a, b = sorted(hit["intron"])
        pieces = [(lo, a - 1), (b + 1, hi)]
    note = f"anticodon {anticodon}; tRNAscan-SE score {hit['score']:g}" + (f"; {hit['note']}" if hit["note"] else "")
    inference = [f"COORDINATES:profile:tRNAscan-SE:{VERSION}"]
    return api.trna_features(gene, "tRNA", strand, pieces, length,
                             {"product": [product], "note": [note], "inference": inference})


def run(job, workdir, operation, items, output, into=None, apply=False, busy=None, add_to=None,
        model="organellar", pseudo=False, replace=False):
    if operation != "annotate.trna" or not items:
        raise ValueError("Choose DNA sequences to search for tRNAs")
    if model not in MODELS or not all(isinstance(v, bool) for v in (pseudo, replace)):
        raise ValueError("Invalid tRNAscan-SE options")
    api.steps(job, "Searching for tRNAs", "Saving annotations")
    records, fasta = [], []
    for index, item in enumerate(items):
        record = api.records(item)[0]
        sequence = str(record.seq).upper()
        if item.get("protein") or not sequence:
            raise ValueError(f"{item['label']}: choose a DNA sequence")
        circular = record.annotations.get("topology") == "circular"
        fasta.append(f">s{index}\n{sequence + (sequence[:WRAP] if circular and len(sequence) > WRAP else '')}\n")
        records.append(record)
    (workdir / "input.fa").write_text("".join(fasta), encoding="ascii", errors="replace")
    api.check_version(job, ENGINE, workdir)
    flag = MODELS[model][0].split()
    args = ["tRNAscan-SE", *flag, "-q", "--thread", str(max(1, int(job.get("cores") or 1))),
            "-o", "/data/trna.txt", "/data/input.fa"]
    api.conda_run(job, ENGINE, ["env", "LC_ALL=C", *args], workdir)
    found = read_table((workdir / "trna.txt").read_text(encoding="utf-8", errors="replace"))
    api.step(job, 1)
    pairs = []
    for index, record in enumerate(records):
        hits = [h for h in found.get(f"s{index}", []) if min(h["begin"], h["end"]) <= len(record)  # (copies past the end: again)
                and (pseudo or "pseudo" not in h["note"].lower())]
        pairs.append([features(hit, len(record)) for hit in hits])
    api.trna_annotate(job, workdir, items, records, pairs, ("tRNA",), replace, into, apply, busy)
