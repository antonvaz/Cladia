"""tRNA searches (ARAGORN, tRNAscan-SE): a hit as gene + RNA features, and the
hits added to the sequences' annotations."""

from . import job_outputs, job_progress, transfer
from .genbank import editor_to_record, record_to_editor, write_record


def _placed(pieces, length):
    """1-based (start, end) pieces, possibly past a circular sequence's end ->
    0-based inclusive pieces in the sequence, in order (across the origin: the
    piece at the end first)."""
    out = []
    for s, e in pieces:
        if e <= length:
            out.append((s - 1, e - 1))
        elif s > length:
            out.append((s - 1 - length, e - 1 - length))
        else:
            out += [(s - 1, length - 1), (0, e - 1 - length)]
    return out


def features(gene, kind, strand, pieces, length, notes):
    """[gene, RNA] editor features. pieces: the exons, 1-based (start, end), ascending."""
    def feature(type_, locations, qualifiers):
        out = {"name": gene, "type": type_, "strand": strand, "notes": {"gene": [gene], **qualifiers},
               "start": locations[0][0], "end": locations[-1][1]}
        if len(locations) > 1:
            out["locations"] = [{"start": s, "end": e} for s, e in locations]
        return out
    return [feature("gene", _placed([(pieces[0][0], pieces[-1][1])], length), {}),
            feature(kind, _placed(pieces, length), notes)]


def annotate(job, workdir, items, records, found, kinds, replace, into, apply, busy):
    """The found features ([gene, RNA] pairs, a list per item) added to each sequence, but
    those it has already. kinds: the RNA types searched for (replace: the sequence's
    own, with their genes, go first)."""
    def facts(feature):
        return feature["type"], feature["strand"], transfer.feature_spans(feature.get("locations") or [feature], n)

    results = []
    for index, (item, record, pairs) in enumerate(zip(items, records, found, strict=True)):
        n = len(record)
        data = record_to_editor(record)
        existing = [facts(f) for f in data["features"] if f["type"] in kinds]
        if replace:
            data["features"] = [f for f in data["features"] if f["type"] not in kinds and not (
                f["type"] == "gene" and any(transfer.same_feature((rna[0], *facts(f)[1:]), rna) for rna in existing))]
            existing = []
        new = [pair for pair in pairs if not any(transfer.same_feature(facts(pair[1]), other) for other in existing)]
        data["features"] += [feature for pair in new for feature in pair]
        path = workdir / f"result{index}.gb"
        write_record(editor_to_record(data, original=record), path)
        results.append((item, path))
        job["log"] += f"{item['label']}: {len(pairs)} gene{'s' if len(pairs) != 1 else ''} found, {len(new)} added\n"
        job_progress.step(job, 1, (index + 1) / len(items))
    job_outputs.annotated(job, workdir, results, "_trnas", into, apply, busy)
