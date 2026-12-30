"""Nothing is lost silently: each of these lost or damaged something until the audit of 30 Dec 2026."""
import json
import os
import random
import threading
import time
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
from fastapi.testclient import TestClient

from cladia import config, genbank, history, item_inputs, library, projects, request_context, tool_registry
from cladia.server import app

BASES = "".join(random.Random(1).choices("ACGT", k=900))


@pytest.fixture
def client(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "DATA_DIR", tmp_path)
    monkeypatch.setattr(config, "APP_DIR", tmp_path / ".cladia")
    monkeypatch.setattr(request_context, "LOCKS", {})
    monkeypatch.setattr(request_context, "UNSAVED", set())
    library.ensure_folders()
    return TestClient(app, headers={"X-Cladia-Window": "main"})


def record(name, sequence=BASES, features=()):
    made = SeqRecord(Seq(sequence), id=name, name=name, description="")
    made.annotations.update(molecule_type="DNA", topology="linear")
    made.features = list(features)
    return made


def a_list(name="L", n=4):
    gene = lambda i: SeqFeature(SimpleLocation(0, 30, 1), type="gene", qualifiers={"gene": [f"g{i}"]})
    return library.add_list([record(f"s{i}", BASES[i:], [gene(i)]) for i in range(n)], name)


# ── Files of items with the same name ──

def test_mappings_and_comparisons_of_one_name_keep_their_own_files(client, tmp_path):
    made = []
    for i in range(3):
        for name in ("m.bam", "m.bam.bai", "r.tsv", "x.xmfa"):
            (tmp_path / name).write_text(f"{name}{i}")
        made.append((library.add_mapping({"n": i}, "sample", tmp_path / "m.bam", tmp_path / "r.tsv"),
                     library.add_comparison({"n": i}, "sample", tmp_path / "x.xmfa")))
    entries = {e["id"]: e for e in library.load()}
    read = lambda name: (library.library_dir() / name).read_text()
    for i, (mapping, comparison) in enumerate(made):
        assert read(entries[mapping]["bam"]) == f"m.bam{i}" and read(entries[mapping]["bam"] + ".bai") == f"m.bam.bai{i}"
        assert read(entries[mapping]["reads"]) == f"r.tsv{i}" and read(entries[comparison]["xmfa"]) == f"x.xmfa{i}"
    assert not list(library.library_dir().glob("*.copying"))


def test_a_file_two_items_share_stays_when_one_is_deleted(client):
    """Libraries where the old bug already happened."""
    first, second = library.add_sequence(record("a"), "a"), library.add_sequence(record("b"), "b")
    (library.library_dir() / "shared.bam").write_text("reads")
    entries = library.load()
    for e in entries:
        e["bam"] = "shared.bam"
    library._save(entries)
    library.remove([first], trash=True)
    assert (library.library_dir() / "shared.bam").read_text() == "reads"
    assert not library.get_item(second)["missing"]
    library.restore([library.trash_items()[0]["id"]])
    assert all((library.library_dir() / e["bam"]).read_text() == "reads" for e in library.load())


def test_results_of_one_name_published_at_once(client):
    made = []
    def add(k):
        made.append((k, library.add_sequence(record("same", "ACGT" * (k + 5)), "same")))
    threads = [threading.Thread(target=add, args=(k,)) for k in range(8)]
    [t.start() for t in threads]
    [t.join() for t in threads]
    items = library.item_map()
    assert len(made) == 8 and all(len(library.records(items[i])[0]) == 4 * (k + 5) for k, i in made)


# ── Saving over something else ──

def test_a_save_after_another_windows_save_asks_first(client):
    item = library.add_sequence(record("s"), "s")
    mine, other = (client.get(f"/api/sequences/{item}").json() for _ in range(2))
    other["sequence"] += "GGGG"
    assert client.put(f"/api/sequences/{item}", json=other, headers={"X-Cladia-Window": "other"}).status_code == 200
    assert client.put(f"/api/sequences/{item}", json=mine).status_code == 412
    assert len(library.records(library.get_item(item))[0]) == 904  # nothing written
    assert client.put(f"/api/sequences/{item}", json={**mine, "force": True}).status_code == 200
    assert len(library.records(library.get_item(item))[0]) == 900
    # saving twice from one window needs no question: each answer brings the new revision
    again = client.get(f"/api/sequences/{item}").json()
    for _ in range(2):
        again["sequence"] += "A"
        answer = client.put(f"/api/sequences/{item}", json=again)
        assert answer.status_code == 200
        again["revision"] = answer.json()["data"]["revision"]


def test_a_save_never_lands_on_another_sequence_of_the_list(client):
    made = a_list()
    data = client.get(f"/api/sequences/{made}-2").json()
    data["sequence"] += "TTTT"
    client.post("/api/library/remove", json={"ids": [f"{made}-0"]})  # the ids after it move up
    assert client.put(f"/api/sequences/{made}-2", json=data).status_code == 409
    assert [m["name"] for m in library.record_meta(library.get_item(made)["path"])] == ["s1", "s2", "s3"]


# ── GenBank details ──

GENBANK = """LOCUS       plas                     900 bp    DNA     circular PLN 01-JAN-2020
DEFINITION  test.
ACCESSION   plas
VERSION     plas.1
FEATURES             Location/Qualifiers
     source          1..900
                     /organism="X y"
     CDS             join(complement(100..150),400..450)
                     /gene="rps12"
                     /trans_splicing
                     /translation="KEEPME"
     CDS             join(700..750,850..900,1..60)
                     /gene="wrap3"
                     /translation="KEEPME"
     misc_feature    order(200..210,220..230)
                     /note="ord"
     misc_feature    300^301
                     /note="site"
ORIGIN
""" + "".join(f"{i + 1:>9} {BASES.lower()[i:i + 60]}\n" for i in range(0, 900, 60)) + "//\n"


def test_opening_and_saving_keeps_every_location_and_translation(client, tmp_path):
    (tmp_path / "plas.gb").write_text(GENBANK)
    (item,), _ = library.import_paths([tmp_path / "plas.gb"])
    facts = lambda: sorted((f.type, str(f.location), str(sorted(f.qualifiers.items()))) for f in library.records(library.get_item(item))[0].features)
    before = facts()
    assert client.put(f"/api/sequences/{item}", json=client.get(f"/api/sequences/{item}").json()).status_code == 200
    assert facts() == before


# ── Saved versions ──

@pytest.mark.parametrize("change", ["annotations", "add", "sort", "take", "delete", "circularize"])
def test_every_change_of_a_list_can_be_undone_from_its_versions(client, change):
    made = a_list()
    path = Path(library.get_item(made)["path"])
    original = path.read_bytes()
    post = lambda route, body: client.post(f"/api/library/{route}", json=body)
    if change == "circularize":
        looped = library.records(library.get_item(f"{made}-0"))[0]
        looped.seq = looped.seq + looped.seq[:40]
        library.save_record(library.get_item(f"{made}-0"), looped)
        original = path.read_bytes()
    answer = {"annotations": lambda: post("remove-annotations", {"ids": [made]}),
              "add": lambda: post("add-to-list", {"id": made, "ids": [library.add_sequence(record("extra"), "extra")]}),
              "sort": lambda: post("sort", {"id": made, "key": "name", "descending": True}),
              "take": lambda: post("take-out", {"ids": [f"{made}-3"]}),
              "delete": lambda: post("remove", {"ids": [f"{made}-1"]}),
              "circularize": lambda: post("circularize", {"ids": [made]})}[change]()
    assert answer.status_code == 200 and path.read_bytes() != original
    versions = client.get(f"/api/library/{made}/history").json()
    assert client.post(f"/api/library/{made}/history", json={"index": versions["current"] - 1}).status_code == 200
    assert path.read_bytes() == original


def test_versions_catch_up_with_a_file_changed_without_one(client):
    made = a_list()
    item = library.get_item(made)
    history.checkpoint(made, item["path"])
    library._splice(Path(item["path"]), {0: None})  # as Cladia did until this audit
    now = Path(item["path"]).read_bytes()
    versions = client.get(f"/api/library/{made}/history").json()
    assert len(versions["versions"]) == 2 and versions["current"] == 1
    assert client.post(f"/api/library/{made}/history", json={"index": 0}).status_code == 200
    assert client.post(f"/api/library/{made}/history", json={"index": 1}).status_code == 200
    assert Path(item["path"]).read_bytes() == now


def test_a_damaged_version_index_doesnt_stop_saving(client):
    item = library.add_sequence(record("h"), "h")
    data = client.get(f"/api/sequences/{item}").json()
    data["sequence"] += "A"
    client.put(f"/api/sequences/{item}", json=data)
    folder = history.directory(item)
    blobs = set(folder.glob("*.gz"))
    (folder / "index.json").write_bytes(b"\0" * 50)
    data = client.get(f"/api/sequences/{item}").json()
    data["sequence"] += "C"
    assert client.put(f"/api/sequences/{item}", json=data).status_code == 200
    assert (folder / "index.damaged.json").exists() and blobs <= set(folder.glob("*.gz"))


# ── The library's list ──

def test_a_damaged_library_list_comes_back_from_its_backup(client):
    item = library.add_sequence(record("a"), "a")
    assert library.recover_items() is None  # fine: only backed up
    path = library._items_file()
    good = path.read_bytes()
    path.write_bytes(b"\0" * len(good))  # what a power cut leaves
    assert "backup" in library.recover_items()
    assert path.read_bytes() == good and library.get_item(item)["name"] == "a"
    assert len(list(config.APP_DIR.glob("items.damaged-*.json"))) == 1
    path.unlink()
    assert "backup" in library.recover_items() and path.read_bytes() == good


def test_the_backup_is_never_made_from_a_damaged_list(client):
    library.add_sequence(record("a"), "a")
    library.back_up_items()
    good = library._backup_file().read_bytes()
    library._items_file().write_bytes(b"{")
    library.back_up_items()
    assert library._backup_file().read_bytes() == good


# ── Data tracks ──

def test_a_sequence_with_tracks_isnt_grouped_without_them(client):
    a, b = library.add_sequence(record("a"), "a"), library.add_sequence(record("b"), "b")
    library.add_tracks("track type=bedGraph\na\t0\t10\t1.5\n", library.get_item(a), "t.bedgraph")
    answer = client.post("/api/library/group", json={"ids": [a, b], "name": "G"})
    assert answer.status_code == 400 and "data tracks" in answer.json()["detail"]
    assert library.data_tracks(library.get_item(a))


# ── Closing with unsaved changes ──

def test_a_window_with_unsaved_changes_is_asked_about_however_old_its_lock(client):
    item = library.add_sequence(record("a"), "a")
    client.post("/api/locks", json={"window": "main", "ids": [item], "dirty": True})
    request_context.LOCKS[item]["until"] = time.time() - 1000  # the PC slept
    request_context._free()
    assert request_context.unsaved_windows() == {"main"}
    client.post("/api/locks", json={"window": "main", "ids": [item], "dirty": False})  # saved
    assert request_context.unsaved_windows() == set()


# ── Settings ──

def test_settings_that_cant_be_read_arent_replaced_by_the_defaults(client, monkeypatch):
    config.save_settings({"submitters": [{"name": "Lab"}], "ncbi_email": "lab@example.org"})
    before = (config.APP_DIR / "settings.json").read_bytes()
    monkeypatch.setattr(config.time, "sleep", lambda s: None)
    real = Path.read_text
    def busy(self, *args, **kwargs):
        if self.name == "settings.json":
            raise PermissionError("in use")
        return real(self, *args, **kwargs)
    monkeypatch.setattr(Path, "read_text", busy)
    with pytest.raises(PermissionError):
        config.save_settings({"cores": 2})
    assert (config.APP_DIR / "settings.json").read_bytes() == before


def test_damaged_settings_are_kept_beside_the_new_ones(client):
    config.APP_DIR.mkdir(exist_ok=True)
    (config.APP_DIR / "settings.json").write_text('{"ncbi_email": "lab@exa')
    config.save_settings({"cores": 2})
    assert config.setting("cores") == 2
    assert "lab@exa" in (config.APP_DIR / "settings.damaged.json").read_text()


def test_settings_changed_at_the_same_time_all_stay(client):
    tasks = [lambda k=k: config.change_setting("blast_databases", lambda dbs: dbs + [{"name": f"db{k}"}]) for k in range(6)]
    tasks += [lambda k=k: tool_registry.save_tool_settings(f"tool{k}", {"key": k}) for k in range(6)]
    threads = [threading.Thread(target=t) for t in tasks]
    [t.start() for t in threads]
    [t.join() for t in threads]
    assert len(json.loads((config.APP_DIR / "settings.json").read_text())["blast_databases"]) == 6
    assert [tool_registry.tool_setting(f"tool{k}", "key") for k in range(6)] == list(range(6))


# ── Exports ──

def test_a_failed_export_leaves_the_original_as_it_was(client, tmp_path, monkeypatch):
    original = tmp_path / "orig.gb"
    genbank.write_record(record("orig"), original)
    before = original.read_bytes()
    (item,), _ = library.import_paths([original])
    def full(fd):
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(os, "fsync", full)
    answer = client.post(f"/api/library/{item}/write-back")
    assert answer.status_code == 400 and "Couldn't write orig.gb" in answer.json()["detail"]
    assert original.read_bytes() == before and not list(tmp_path.glob("*.saving"))


def test_exports_use_the_systems_line_ends(tmp_path):
    item_inputs.write_out(tmp_path / "x.txt", "a\nb\n")
    assert (tmp_path / "x.txt").read_bytes() == f"a{os.linesep}b{os.linesep}".encode()


# ── Left behind by a crash ──

def test_uploads_whose_job_never_ended_are_cleaned_up(client):
    left = projects.transfer_root() / "upload-abc"
    left.mkdir(parents=True)
    (left / "r.fastq").write_text("@r\n")
    (projects.transfer_root() / "upload-1-2.bam").write_text("x")
    projects.recover_transfers()
    assert not list(projects.transfer_root().glob("upload-*"))
