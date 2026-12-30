"""Explicit host capabilities for engine modules (tool_plugins/).

A service of a pure module is that function itself; one that changes the library, runs
a program or reads the settings is asked through its module each time.
"""
from . import execution as _execution, job_outputs as _outputs, job_progress as _progress
from . import config as _config, blastdb as _blastdb
from .genbank import file_format, read_records, write_fasta, write_record, editor_to_record, record_to_editor, genetic_code, genetic_code_label, genetic_code_numbers, looks_protein, rotated_feature, turned
from .blast_support import parse_blast, BLAST_PROGRAMS
from . import formats as _formats
from . import library as _library
from . import mapping as _mapping
from . import ncbi as _ncbi
from . import orfs as _orfs
from . import primers as _primers
from . import sanger as _sanger
from . import transfer as _transfer
from . import trnas as _trnas
from . import conda as _conda
from . import run_details as _run_details
from . import align_io as _align_io
from . import distance_tree as _distance_tree


def setting(name):
    return _config.setting(name)


formats_read_xmfa = _formats.read_xmfa


# ── Alignment and tree programs' input and output (align_io.py, distance_tree.py) ──

alignment_from_items = _align_io.from_items  # Library sequences without gaps, under opaque ids: (records, rows).
alignment_from_item = _align_io.from_alignment  # An alignment item's rows under opaque ids: (records, rows).
alignment_back = _align_io.back  # A program's aligned FASTA, checked, as records under the rows' names in input order.
alignment_sources = _align_io.sources
tree_rows = _align_io.tree_rows  # An alignment's records renamed for a tree program, and {row name: new name}.


def nexus_alignment(records, protein):
    """Aligned records as a NEXUS DATA block's text."""
    return _formats.write_alignment(records, "nexus", protein)


def newick_from_nexus(text):
    """The first tree of a NEXUS trees file as plain Newick, supports from its comments."""
    return _formats.newick_text(_formats.read_trees(text, "nexus")[0])


distance_tree = _distance_tree.build  # A neighbour-joining or UPGMA tree as Newick, and notes for the log (distance_tree.py).


def add_blast(results, name):
    return _library.add_blast(results, name)


def add_comparison(result, name, xmfa):
    return _library.add_comparison(result, name, xmfa)


def add_mapping(result, name, bam=None, reads=None):
    return _library.add_mapping(result, name, bam, reads)


def add_primers(result, name):
    return _library.add_primers(result, name)


def get_item(item_id):
    return _library.get_item(item_id)


def records(item):
    return _library.records(item)


safe_name = _library.safe_name


def trace_data(item):
    return _library.trace_data(item)


mapping_clipped_reads = _mapping.clipped_reads
mapping_count_reads = _mapping.count_reads
mapping_ends_reference = _mapping.ends_reference
mapping_ends_script = _mapping.ends_script
mapping_extend_ends = _mapping.extend_ends
mapping_merge_origin = _mapping.merge_origin
mapping_read_clips = _mapping.read_clips
mapping_read_consensus = _mapping.read_consensus
mapping_read_counts = _mapping.read_counts
mapping_read_depth = _mapping.read_depth
mapping_read_reads = _mapping.read_reads
mapping_read_stats = _mapping.read_stats
mapping_script = _mapping.script
mapping_summary = _mapping.summary
mapping_write_reads = _mapping.write_reads


def ncbi_identity():
    return _ncbi.identity()


def ncbi_post(url, params, timeout=60):
    """A request to NCBI, spaced to its limit and retried after brief server errors."""
    return _ncbi.post(url, params, timeout)


orfs_find_orfs = _orfs.find_orfs
orfs_overlaps = _orfs.overlaps
primers_circular_design_template = _primers.circular_design_template
primers_design_input = _primers.design_input
primers_map_design = _primers.map_design
primers_normalize = _primers.normalize
primers_parse_design = _primers.parse_design
primers_test_pair = _primers.test_pair
sanger_assemble = _sanger.assemble
transfer_spans = _transfer.feature_spans
transfer_queries = _transfer.queries
transfer_read_hits = _transfer.read_hits
transfer_record_facts = _transfer.record_facts
transfer_same_feature = _transfer.same_feature
transfer_transfer = _transfer.transfer
trna_features = _trnas.features
trna_annotate = _trnas.annotate
TRANSFER_FIELDS = _transfer.FIELDS
MAPPING_READ_TYPES = _mapping.READ_TYPES
MAPPING_COUNT_AWK = _mapping.COUNT_AWK
MAPPING_CLIP_AWK = _mapping.CLIP_AWK
MAPPING_EXTEND = _mapping.EXTEND
MAPPING_MAX_LISTED = _mapping.MAX_LISTED
MAPPING_BASE_QUALITY = _mapping.BASE_QUALITY
MAPPING_READS_MAX = _mapping.READS_MAX
SANGER_NO_QUALITY = _sanger.NO_QUALITY


def tools_image():
    return _config.TOOLS_IMAGE


# ── Optional tools from bioconda (conda.py): ENGINE["conda"] = {"version", "spec", "check", "answer"} ──

def conda_install(job, workdir, engine):
    """Downloads the engine's tool into its own environment (from its lock file)."""
    return _conda.install(job, workdir, engine["id"], engine["conda"]["version"])


def conda_setup(job, workdir, engine):
    """What installing an engine does unless it has an install of its own: its tool, checked to run."""
    conda_install(job, workdir, engine)
    check_version(job, engine, workdir)


def conda_uninstall(job, workdir, engine):
    return _conda.uninstall(job, workdir, engine["id"])


def conda_command(engine, args):
    """args run with the engine's environment first on the PATH (pass to tool_watched)."""
    return _conda.command(engine["id"], engine["conda"]["version"], args)


def conda_run(job, engine, args, workdir, mounts=None):
    """run_container with a program of the engine's own environment."""
    return run_container(job, _config.TOOLS_IMAGE, conda_command(engine, args), workdir, mounts=mounts)


def check_version(job, engine, workdir):
    """Asks the tool its version (ENGINE["conda"]: the "check" command, whose output must have the
    "answer") and records it with ENGINE["citations"], the first of which names the tool."""
    name, version = engine["citations"][0][0], engine["conda"]["version"]
    text = conda_run(job, engine, engine["conda"]["check"], workdir)
    if engine["conda"]["answer"] not in text:
        raise RuntimeError(f"Expected {name} {version}, got {text.strip()[:80]!r}; reinstall it in Settings › Tools")
    record_tool(job, name, version, [dict(zip(("tool", "reference", "url"), c)) for c in engine["citations"]])


def private_volume(name):
    """A volume name of this data folder's own (another library's install or uninstall can't touch it)."""
    return f"cladia-{name}-{_conda.data_key()}"


read_mounts = _mapping.mounts_for


def local_databases():
    return _blastdb.databases()


def tool_setting(engine_id, key, default=None):
    from .tool_registry import tool_setting as read_setting
    value = read_setting(engine_id, key)
    return default if value is None else value


def record_tool(job, name, version, citations=()):
    return _run_details.record_tool(job, name, version, citations)


def run_container(job, image, args, workdir, mounts=None, entrypoint=None):
    kwargs = {}
    if mounts is not None: kwargs['mounts'] = mounts
    if entrypoint is not None: kwargs['entrypoint'] = entrypoint
    return _execution.tool(job, image, args, workdir, **kwargs)


def tool_watched(job, args, workdir, watch, stdout=False):
    return _execution.tool_watched(job, args, workdir, watch, stdout)


def ensure_tools_image(job):
    return _execution.ensure_tools_image(job)


def volume_create(name):
    return _execution.volume_create(name)


def volume_remove(name):
    return _execution.volume_remove(name)


set_option = _execution.set_option


def in_parallel(job, image, workdir, commands, labels):
    return _execution.in_parallel(job, image, workdir, commands, labels)


def named_record(item, used):
    return _outputs.named_record(item, used)


def annotated(job, workdir, results, suffix, into, apply=False, busy=None):
    return _outputs.annotated(job, workdir, results, suffix, into, apply, busy)


def add_output(job, path, name, kind=None, extra=None, source=None):
    return _outputs.add_output(job, path, name, kind, extra, source)


def attach_alignment_variants(job, item, vcf_text, reference, expected_source_hash, save_copy=False):
    return _outputs.attach_alignment_variants(job, item, vcf_text, reference, expected_source_hash, save_copy)


def create_result_folder(job, name):
    return _outputs.create_result_folder(job, name)


def watch_log(job, path, reader, offset=0):
    return _progress.watch_log(job, path, reader, offset)


def steps(job, *names):
    return _progress.steps(job, *names)


def step(job, at, fraction=None, detail=''):
    return _progress.step(job, at, fraction, detail)


__all__ = [
    'BLAST_PROGRAMS', 'MAPPING_BASE_QUALITY', 'MAPPING_CLIP_AWK', 'MAPPING_COUNT_AWK', 'MAPPING_EXTEND',
    'MAPPING_MAX_LISTED', 'MAPPING_READS_MAX', 'MAPPING_READ_TYPES', 'SANGER_NO_QUALITY', 'TRANSFER_FIELDS',
    'add_blast', 'add_comparison', 'add_mapping', 'add_output', 'add_primers', 'alignment_back',
    'alignment_from_item', 'alignment_from_items', 'alignment_sources', 'annotated',
    'attach_alignment_variants', 'check_version', 'conda_command', 'conda_install', 'conda_run',
    'conda_setup', 'conda_uninstall', 'create_result_folder', 'distance_tree', 'editor_to_record',
    'ensure_tools_image', 'file_format', 'formats_read_xmfa', 'genetic_code', 'genetic_code_label',
    'genetic_code_numbers', 'get_item', 'in_parallel', 'local_databases', 'looks_protein',
    'mapping_clipped_reads', 'mapping_count_reads', 'mapping_ends_reference', 'mapping_ends_script',
    'mapping_extend_ends', 'mapping_merge_origin', 'mapping_read_clips', 'mapping_read_consensus',
    'mapping_read_counts', 'mapping_read_depth', 'mapping_read_reads', 'mapping_read_stats', 'mapping_script',
    'mapping_summary', 'mapping_write_reads', 'named_record', 'ncbi_identity', 'ncbi_post',
    'newick_from_nexus', 'nexus_alignment', 'orfs_find_orfs', 'orfs_overlaps', 'parse_blast',
    'primers_circular_design_template', 'primers_design_input', 'primers_map_design', 'primers_normalize',
    'primers_parse_design', 'primers_test_pair', 'private_volume', 'read_mounts', 'read_records',
    'record_to_editor', 'record_tool', 'records', 'rotated_feature', 'run_container', 'safe_name',
    'sanger_assemble', 'set_option', 'setting', 'step', 'steps', 'tool_setting', 'tool_watched',
    'tools_image', 'trace_data', 'transfer_queries', 'transfer_read_hits', 'transfer_record_facts',
    'transfer_same_feature', 'transfer_spans', 'transfer_transfer', 'tree_rows', 'trna_annotate',
    'trna_features', 'turned', 'volume_create', 'volume_remove', 'watch_log', 'write_fasta', 'write_record',
]
