"""MUSCLE 5: multiple alignment of DNA or protein sequences.

An optional tool: Settings › Tools › Install downloads MUSCLE 5.3 from bioconda
into its own environment (conda.py; lock: locks/muscle-5.3.lock). MUSCLE writes
rows in its own order; they go back in the input order, checked (align_io.py).
"""
import re

from cladia import engine_api as api

VERSION = "5.3"
ENGINE = {
    "id": "muscle", "label": "MUSCLE", "order": 15,
    "blurb": "Accurate multiple alignment of DNA or protein sequences (MUSCLE 5).",
    "supports": ["align.new"], "optional": True, "lane": "compute", "cores": None, "jobKind": "muscle",
    "conda": {"version": VERSION, "spec": "muscle=5.3",
              "check": ["muscle", "-version"], "answer": f"muscle {VERSION}"},
    "storage": {"kind": "linux", "environment": "tools", "paths": ["/opt/cladia-conda/envs/muscle-*"],
                "estimateBytes": 31_000_000},
    "citations": [("MUSCLE", "Edgar (2022), Nature Communications 13:6968",
                   "https://doi.org/10.1038/s41467-022-34630-w")],
    "options": [
        {"key": "algorithm", "label": "Algorithm", "type": "choice", "default": "align", "choices": [
            {"value": "align", "label": "PPP (most accurate, up to a few hundred sequences)"},
            {"value": "super5", "label": "Super5 (large sets, thousands of sequences)"}]},
    ],
}


def _watch(text, progress):
    """MUSCLE rewrites a progress line with \\r: the latest one, and its percentage."""
    lines = [line.strip() for line in re.split(r"[\r\n]+", text) if line.strip()]
    if not lines:
        return None
    percent = re.search(r"(\d+(?:\.\d+)?)%", lines[-1])
    return {"at": 1, "fraction": float(percent.group(1)) / 100 if percent else None, "detail": lines[-1][-160:]}


def run(job, workdir, operation, items, output, add_to=None, algorithm="align"):
    if operation != "align.new" or add_to is not None or len(items) < 2:
        raise ValueError("MUSCLE needs at least two sequences for a new alignment")
    if algorithm not in ("align", "super5"):
        raise ValueError("Choose PPP or Super5")
    api.steps(job, "Preparing sequences", "Aligning", "Saving alignment")
    records, rows = api.alignment_from_items(items)
    api.check_version(job, ENGINE, workdir)
    api.write_fasta(records, workdir / "input.fa")
    api.step(job, 1)
    args = ["muscle", f"-{algorithm}", "/data/input.fa", "-output", "/data/aligned.fa",
            "-threads", str(max(1, int(job.get("cores") or 1)))]
    api.tool_watched(job, api.conda_command(ENGINE, args), workdir, _watch, stdout=True)
    api.step(job, 2, detail="Checking aligned sequences")
    aligned = api.alignment_back(workdir / "aligned.fa", rows, {r.id: str(r.seq) for r in records}, "MUSCLE")
    api.write_fasta(aligned, workdir / "result.fa")
    api.add_output(job, workdir / "result.fa", output, kind="alignment", extra={"sources": api.alignment_sources(rows)})
