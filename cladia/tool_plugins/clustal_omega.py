"""Clustal Omega: multiple alignment of DNA, RNA or proteins.

An optional tool: Settings › Tools › Install downloads Clustal Omega 1.2.4 from
bioconda into its own environment (conda.py; lock: locks/clustal_omega-1.2.4.lock).
Rows are given opaque ids for the run and put back in the input order; the
result is checked (every row back, same residues, one length) before saving.
"""
from cladia import engine_api as api

VERSION = "1.2.4"
ENGINE = {
    "id": "clustal_omega", "label": "Clustal Omega", "order": 20,
    "blurb": "Multiple alignment of DNA, RNA or protein sequences with Clustal Omega.",
    "supports": ["align.new"], "optional": True, "lane": "compute", "cores": None,
    "conda": {"version": VERSION, "spec": "clustalo=1.2.4",
              "check": ["clustalo", "--version"], "answer": VERSION},
    "storage": {"kind": "linux", "environment": "tools", "paths": ["/opt/cladia-conda/envs/clustal_omega-*"],
                "estimateBytes": 34_000_000},
    "citations": [("Clustal Omega", "Sievers et al. (2011)",
                   "https://doi.org/10.1038/msb.2011.75")],
    "options": [
        {"key": "sequence_type", "label": "Sequence type", "type": "choice", "default": "auto", "choices": [
            {"value": "auto", "label": "Detect automatically"}, {"value": "DNA", "label": "DNA"},
            {"value": "RNA", "label": "RNA"}, {"value": "Protein", "label": "Protein"}]},
        {"key": "iterations", "label": "Refinement iterations", "type": "int", "default": 0, "min": 0,
         "help": "Protein alignments only. Zero uses the standard progressive alignment."},
        {"key": "full", "label": "Use the full distance matrix", "type": "bool", "default": False,
         "advanced": True, "help": "Slower and uses more memory for large datasets; otherwise use mBed clustering."},
    ],
}


def _watch(text, progress):
    lines = [line.strip() for line in text.replace("\r", "\n").splitlines() if line.strip()]
    return {"at": 1, "fraction": None, "detail": lines[-1][-160:] if lines else "Aligning sequences"}


def run(job, workdir, operation, items, output, add_to=None, sequence_type="auto", iterations=0, full=False):
    if operation != "align.new" or add_to is not None or len(items) < 2:
        raise ValueError("Clustal Omega needs at least two sequences for a new alignment")
    if isinstance(iterations, bool) or not isinstance(iterations, int) or iterations < 0 or not isinstance(full, bool):
        raise ValueError("Invalid Clustal Omega options")
    if sequence_type not in {"auto", "DNA", "RNA", "Protein"}:
        raise ValueError("Invalid sequence type")
    records, rows = api.alignment_from_items(items)
    originals = {record.id: str(record.seq) for record in records}
    if sequence_type == "auto":
        # FASTA metadata heuristics can misclassify IUPAC ambiguity codes as protein.
        nucleotide = all(set(seq) <= set("ACGTRYSWKMBDHVNU") for seq in originals.values())
        if nucleotide:
            sequence_type = "RNA" if any("U" in seq for seq in originals.values()) else "DNA"
        else:
            proteins = {bool(item.get("protein", api.looks_protein(seq))) for item, seq in zip(items, originals.values())}
            if len(proteins) > 1:
                raise ValueError("Choose either nucleotide sequences or proteins, not a mixture")
            sequence_type = "Protein"
    if sequence_type in {"DNA", "RNA"} and any(not set(seq) <= set("ACGTRYSWKMBDHVN" + ("U" if sequence_type == "RNA" else "T"))
                                               for seq in originals.values()):
        raise ValueError(f"An input contains letters incompatible with {sequence_type}")
    if sequence_type == "RNA" and any("T" in seq for seq in originals.values()):
        raise ValueError("Choose either DNA or RNA sequences, not a mixture")
    if sequence_type != "Protein" and iterations:
        raise ValueError("Clustal Omega refinement iterations require proteins; use zero for DNA/RNA")
    api.steps(job, "Preparing sequences", "Aligning", "Saving alignment")
    api.check_version(job, ENGINE, workdir)
    job["log"] += f"Sequence type: {sequence_type}\n"
    api.write_fasta(records, workdir / "input.fa")
    api.step(job, 1)
    args = ["clustalo", "--infile=/data/input.fa", "--outfile=/data/aligned.fa", "--outfmt=fasta",
            "--output-order=input-order", "--dealign", f"--seqtype={sequence_type}",
            f"--threads={max(1, int(job.get('cores') or 1))}", f"--iterations={iterations}", "--verbose", "--force"]
    if full:
        args.append("--full")
    api.tool_watched(job, api.conda_command(ENGINE, args), workdir, _watch, stdout=True)
    if job.get("cancel"):
        raise RuntimeError("cancelled")
    api.step(job, 2, detail="Checking aligned sequences")
    aligned = api.alignment_back(workdir / "aligned.fa", rows, originals, "Clustal Omega")
    api.write_fasta(aligned, workdir / "result.fa")
    api.add_output(job, workdir / "result.fa", output, kind="alignment", extra={"sources": api.alignment_sources(rows)})
