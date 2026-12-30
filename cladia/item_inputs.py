"""Item resolution and validation errors independent of HTTP."""
import os
from pathlib import Path

from . import library
from .files import write_whole


class InputError(ValueError):
    def __init__(self, status_code, detail):
        super().__init__(detail)
        self.status_code = status_code
        self.detail = detail


def _item_in(items_by_id, item_id):
    """An item from an already-listed library (one pass for requests that look up many)."""
    if not isinstance(item_id, str):
        raise InputError(400, "Invalid library item ID")
    item = items_by_id.get(item_id)
    if item is None:
        raise InputError(404, f"Not in the list: {item_id}")
    if item["missing"]:
        raise InputError(404, f"Cladia's copy is gone (deleted outside Cladia?): {item['path']}")
    return item

def _item(item_id):
    return _item_in(library.item_map(), item_id)

def _sequences(ids, items_by_id=None):
    """Sequence items for the given ids; a sequence list stands for all its sequences."""
    by_id = library.item_map() if items_by_id is None else items_by_id
    every = by_id.values()
    result, seen = [], set()
    for item_id in ids:
        for child in library.children(_item_in(by_id, item_id), every):
            if child["kind"] == "sequence" and child["id"] not in seen:
                seen.add(child["id"])
                result.append(child)
    return result


def result_folder(req, items):
    """Where a request's results go: the folder it names, else its items' own."""
    return library.result_folder(items, req.folder if "folder" in req.model_fields_set else library.DEFAULT_FOLDER)


def write_out(path, data):
    """An export: text (with the system's line ends) or bytes, written whole or not at all,
    so a full disk or a file open elsewhere doesn't spoil the one that was there."""
    try:
        write_whole(path, data.replace("\n", os.linesep) if isinstance(data, str) else data)
    except OSError as e:
        raise InputError(400, f"Couldn't write {Path(path).name}: {e.strerror or e}")
