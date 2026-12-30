"""Regression checks for file ownership across Trash, ZIPs and saved versions."""
import gzip
import json
import os
import zipfile
from pathlib import Path

import pytest

from cladia import action_delete, config, history, library, projects


@pytest.fixture
def store(tmp_path, monkeypatch):
    def open_store(name):
        monkeypatch.setattr(config, "DATA_DIR", tmp_path / name)
        monkeypatch.setattr(config, "APP_DIR", config.DATA_DIR / ".cladia")
        library.ensure_folders()
        return library.library_dir()

    open_store("original")
    return open_store


FILES = {"one.fastq": b"first", "two.fastq.gz": gzip.compress(b"second")}


def reads():
    for name, data in FILES.items():
        (library.library_dir() / name).write_bytes(data)
    return library.add_reads({}, list(FILES), "sample")


def check_reads(item_id):
    paths = library.reads_data(library.get_item(item_id))["paths"]
    assert [Path(p).read_bytes() for p in paths] == list(FILES.values())


def test_undo_and_restore_with_conflict(store):
    item = reads()
    action_delete.undo(action_delete.perform([item]))
    check_reads(item)
    library.remove([item], trash=True)
    tid = library.trash_items()[0]["id"]
    with pytest.raises(ValueError):
        library.restore([tid, tid])
    conflict = library.library_dir() / "two.fastq.gz"
    conflict.write_bytes(b"other")
    assert library.restore([tid]) == [item]
    check_reads(item)
    assert conflict.read_bytes() == b"other"
    with pytest.raises(FileNotFoundError):
        library.restore([tid])


@pytest.mark.parametrize("empty", [True, False])
def test_project_reads_have_independent_names(store, tmp_path, empty):
    original = reads()
    archive = tmp_path / "export.zip"
    projects.export_zip(archive, include_reads=True)
    if empty:
        store("empty")
    projects.import_zip(archive)
    imported = library.load()[-1]["id"]
    check_reads(imported)
    assert not library.check_integrity()["unreferenced"]
    library.remove([imported], trash=True)
    if not empty:
        check_reads(original)


@pytest.mark.parametrize("include", [True, False])
def test_project_trash_respects_reads_option(store, tmp_path, include):
    library.remove([reads()], trash=True)
    archive = tmp_path / "export.zip"
    projects.export_zip(archive, include_trash=True, include_reads=include)
    with zipfile.ZipFile(archive) as z:
        entry = json.loads(z.read("project.json"))["trash"][0]["entry"]
        assert entry["read_files"] == (list(FILES) if include else [])
        assert {Path(n).name for n in z.namelist()} & FILES.keys() == (set(FILES) if include else set())
    store("new")
    projects.import_zip(archive)
    item, = library.restore([library.trash_items()[0]["id"]])
    if include:
        check_reads(item)
    else:
        assert library.reads_data(library.get_item(item))["removed"]


@pytest.mark.parametrize("trash", [True, False])
def test_delete_batch_rollback(store, tmp_path, monkeypatch, trash):
    item = reads()
    group = library.import_text("set.fasta", ">a\nACGT\n>b\nTGCA\n")[0][0]
    before = {p: p.read_bytes() for p in library.library_dir().iterdir()}
    entries = library.load()

    def fail(*args):
        raise OSError("index failure")

    monkeypatch.setattr(library, "_save", fail)
    with pytest.raises(OSError, match="index failure"):
        library.remove([group + "-0", item], trash=trash)
    assert library.load() == entries
    assert {p: p.read_bytes() for p in library.library_dir().iterdir()} == before
    assert not list(library.trash_dir().glob("*"))
    assert not list(config.APP_DIR.glob("delete-*"))
    projects.export_zip(tmp_path / "after.zip", include_trash=True)


@pytest.mark.skipif(os.name != "nt", reason="Windows file sharing")
def test_locked_fastq_rolls_back(store, tmp_path):
    item = reads()
    with (library.library_dir() / "two.fastq.gz").open("rb"), pytest.raises(PermissionError):
        library.remove([item], trash=True)
    check_reads(item)
    assert not list(library.trash_dir().iterdir())
    projects.export_zip(tmp_path / "after.zip", include_trash=True)


@pytest.mark.parametrize("undo", [True, False])
def test_restore_with_a_missing_file(store, undo):
    item = reads()
    (library.library_dir() / "one.fastq").unlink()
    action = action_delete.perform([item])
    if undo:
        action_delete.undo(action)
    else:
        assert library.restore([library.trash_items()[0]["id"]]) == [item]
    assert library.reads_data(library.get_item(item))["present"] == ["two.fastq.gz"]
    assert [i["file"] for i in library.check_integrity()["issues"]] == ["one.fastq"]
    assert not library.trash_items()
    if undo:
        action_delete.validate_redo(action)


@pytest.mark.parametrize("damaged_first", [True, False])
def test_missing_file_never_becomes_another_items(store, damaged_first):
    damaged = reads()
    for name in FILES:
        (library.library_dir() / name).unlink()
    library.remove([damaged], trash=True)
    bad = library.trash_items()[0]["id"]
    whole = reads()
    library.remove([whole], trash=True)
    good, = {t["id"] for t in library.trash_items()} - {bad}
    library.restore([bad, good] if damaged_first else [good, bad])
    check_reads(whole)
    assert not library.reads_data(library.get_item(damaged))["present"]
    library.drop_read_files(library.get_item(damaged))
    check_reads(whole)


@pytest.mark.parametrize("lost", ["m.bam", "m.bam.bai"])
def test_restore_mapping_missing_bam_or_index(store, lost):
    folder = library.library_dir()
    (folder / "m.mapping.json").write_text("{}")
    kept, = {"m.bam", "m.bam.bai"} - {lost}
    (folder / kept).write_bytes(b"kept")
    item = library._register(folder / "m.mapping.json", "mapping", {"name": "m", "bam": "m.bam"})
    library.remove([item], trash=True)
    library.restore([library.trash_items()[0]["id"]])
    assert (folder / kept).read_bytes() == b"kept"
    assert [i["file"] for i in library.check_integrity()["issues"]] == [lost]


def test_versions_follow_rename_and_restore(store, monkeypatch):
    monkeypatch.setattr(library, "BIG_LIST", 0)
    group = library.import_text("set.fasta", ">a\nACGT\n>b\nTGCA\n")[0][0]
    item = group + "-0"
    library.edit_metadata(library.get_item(item), {"organism": "example"})
    library.rename(library.get_item(item), "new name")
    assert len(library.saved_versions(library.get_item(item))["versions"]) == 3
    for index, name in [(0, "a"), (2, "new_name")]:
        library.restore_version(library.get_item(item), index)
        assert library.get_item(item)["name"] == name
        assert library.saved_versions(library.get_item(item))["current"] == index
    with pytest.raises(ValueError, match="already belongs"):
        library.rename(library.get_item(item), "b")
    assert library.get_item(item)["name"] == "new_name"


def test_rename_back_reconnects_legacy_history(store, monkeypatch):
    monkeypatch.setattr(library, "BIG_LIST", 0)
    group = library.import_text("set.fasta", ">a\nACGT\n>b\nTGCA\n")[0][0]
    item = group + "-0"
    library.rename(library.get_item(item), "renamed")
    # Recreate the layout left by older versions of Cladia.
    history.directory(history.record_owner(group, "renamed")).rename(
        history.directory(history.record_owner(group, "a")))
    library.rename(library.get_item(item), "a")
    assert len(library.saved_versions(library.get_item(item))["versions"]) == 3


def named(group, name):
    return next(i for i in library.items() if i["parent"] == group and i["name"] == name)


def descriptions(group, name):
    owner = library.saved_versions(named(group, name))["owner"]
    return [history.data(owner, v["index"]).split(b"DEFINITION", 1)[1].split(b"\n")[0].strip().decode()
            for v in history.versions(owner)["versions"]]


def test_reusing_a_deleted_sequences_name(store, monkeypatch):
    monkeypatch.setattr(library, "BIG_LIST", 0)
    group = library.import_text("set.fasta", ">a\nACGT\n>b\nTGCA\n>c\nGGCC\n")[0][0]
    for name in "abc":
        library.edit_metadata(named(group, name), {"description": f"was {name}"})
    old = {name: descriptions(group, name) for name in "abc"}
    library.remove([named(group, "a")["id"]], trash=True)
    library.rename(named(group, "b"), "a")
    assert descriptions(group, "a")[:2] == old["b"]  # its own versions, not the deleted one's
    library.remove([named(group, "a")["id"]], trash=True)
    library.rename(named(group, "c"), "a")  # a second time
    assert descriptions(group, "a")[:2] == old["c"]
    library.rename(named(group, "a"), "c")  # given up: the latest set aside is back under the name
    folder = history.directory(history.record_owner(group, "a"))
    assert len(json.loads((folder / "index.json").read_text())["versions"]) == 3
    assert descriptions(group, "c")[:2] == old["c"]


def test_rename_to_a_name_with_older_versions(store, monkeypatch):
    """Cladia used to leave the versions under the old name; edited since, the
    record has its own, and going back to that name must work."""
    monkeypatch.setattr(library, "BIG_LIST", 0)
    group = library.import_text("set.fasta", ">a\nACGT\n>b\nTGCA\n")[0][0]
    library.edit_metadata(named(group, "a"), {"description": "first"})
    follow = library._follow_record_name
    monkeypatch.setattr(library, "_follow_record_name", lambda updated, owner, old_name: owner)
    library.rename(named(group, "a"), "x")
    monkeypatch.setattr(library, "_follow_record_name", follow)
    library.edit_metadata(named(group, "x"), {"description": "second"})
    library.rename(named(group, "x"), "a")
    assert descriptions(group, "a")[-1] == "second."


def test_failed_rename_keeps_both_histories(store, monkeypatch):
    monkeypatch.setattr(library, "BIG_LIST", 0)
    group = library.import_text("set.fasta", ">a\nACGT\n>b\nTGCA\n>c\nGGCC\n")[0][0]
    for name in "ab":
        library.edit_metadata(named(group, name), {"description": f"was {name}"})
    library.remove([named(group, "a")["id"]], trash=True)
    source = history.directory(history.record_owner(group, "b"))
    target = history.directory(history.record_owner(group, "a"))
    before = (target / "index.json").read_bytes()
    rename = Path.rename

    def fail(self, to):
        if self == source:
            raise OSError("in use")
        return rename(self, to)

    monkeypatch.setattr(Path, "rename", fail)
    with pytest.raises(OSError, match="in use"):
        library.rename(named(group, "b"), "a")
    assert (target / "index.json").read_bytes() == before
    assert descriptions(group, "b")[-1] == "was b."
