from __future__ import annotations

from argparse import ArgumentParser
from collections import defaultdict, deque
from collections.abc import Callable, Sequence
import csv
from dataclasses import dataclass
import gzip
from importlib import import_module
from importlib.metadata import version
import io
import logging
import os
from pathlib import Path
import shutil
import sys
import tempfile

CONVERTALIS_COLUMNS = (
    "query",
    "target",
    "taxid",
    "taxname",
    "pident",
    "alnlen",
    "qstart",
    "qend",
    "qlen",
    "tstart",
    "tend",
    "tlen",
    "evalue",
    "bits",
    "qcov",
    "tcov",
)
ENVIRONMENTAL_COLUMNS = tuple(
    column for column in CONVERTALIS_COLUMNS if column not in ("taxid", "taxname")
)
SOURCE_DATABASES = {
    "uniref.a3m": ("uniref30_2302_db", "uniref30", True),
    "bfd.mgnify30.metaeuk30.smag30.a3m": (
        "colabfold_envdb_202108_db",
        "environmental",
        False,
    ),
}
OUTPUT_COLUMNS = (
    "query_id",
    "query_index",
    "msa_file",
    "combined_msa_file",
    "target_id",
    "source_database",
    "taxid",
    "taxname",
    "pairing_eligible",
    "pident",
    "alnlen",
    "qstart",
    "qend",
    "qlen",
    "tstart",
    "tend",
    "tlen",
    "evalue",
    "bits",
    "qcov",
    "tcov",
    "msa_rank",
)


@dataclass(frozen=True)
class QueryEntry:
    key: str
    query_id: str
    query_index: int


@dataclass(frozen=True)
class ExportSummary:
    query_count: int
    hit_count: int
    zero_taxid_count: int
    environmental_hit_count: int


@dataclass(frozen=True)
class SourceExport:
    source_database: str
    subdirectory: str
    has_taxonomy: bool
    hit_dir: Path
    msa_dir: Path


def read_lookup(path: Path) -> list[QueryEntry]:
    entries = []
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), start=1):
            if len(row) != 3:
                raise ValueError(f"Invalid qdb.lookup row {line_number}: {row}")
            entries.append(QueryEntry(row[0], row[1], int(row[2])))
    keys = [entry.key for entry in entries]
    query_ids = [entry.query_id for entry in entries]
    if len(keys) != len(set(keys)):
        raise ValueError("qdb.lookup contains duplicate database keys")
    if len(query_ids) != len(set(query_ids)):
        raise ValueError("Input FASTA identifiers must be unique for taxonomy export")
    return entries


def read_msa_headers(path: Path) -> list[list[str]]:
    headers = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                header = line[1:].strip().split()
                if not header:
                    raise ValueError(f"Empty A3M header in {path}")
                headers.append(header)
    if not headers:
        raise ValueError(f"No A3M records found in {path}")
    return headers[1:]


def matching_hit(
    header: list[str],
    candidates: deque[dict[str, str]],
    query_id: str,
) -> dict[str, str]:
    if len(header) != 10:
        raise ValueError(f"Expected MMseqs msa-format-mode 6 header for {header[0]}")
    # Mode 6 headers are zero-based inclusive; convertalis coordinates are one-based inclusive.
    signature = tuple(
        int(header[index]) + offset
        for index, offset in ((4, 1), (5, 1), (6, 0), (7, 1), (8, 1), (9, 0))
    )
    for hit in candidates:
        coordinates = tuple(
            int(hit[column]) for column in ("qstart", "qend", "qlen", "tstart", "tend", "tlen")
        )
        if (
            coordinates == signature
            and float(hit["bits"]) == float(header[1])
            and float(hit["evalue"]) == float(header[3])
        ):
            candidates.remove(hit)
            return hit
    raise ValueError(f"No matching alignment metadata for {header[0]} in query {query_id}")


def read_hit_metadata(
    path: Path,
    has_taxonomy: bool,
) -> dict[str, deque[dict[str, str]]]:
    hits: dict[str, deque[dict[str, str]]] = defaultdict(deque)
    if not path.exists():
        return hits
    columns = CONVERTALIS_COLUMNS if has_taxonomy else ENVIRONMENTAL_COLUMNS
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, values in enumerate(csv.reader(handle, delimiter="\t"), start=1):
            if len(values) != len(columns):
                raise ValueError(f"Invalid convertalis row {line_number} in {path}")
            row = dict(zip(columns, values, strict=True))
            if has_taxonomy and not row["taxid"].isdigit():
                raise ValueError(f"Invalid TaxID for {row['target']} in {path}: {row['taxid']}")
            if not has_taxonomy:
                row.update(taxid="", taxname="")
            hits[row["target"]].append(row)
    return hits


def write_hit_table(
    lookup_path: Path,
    sources: list[SourceExport],
    output_path: Path,
    msa_filenames: dict[int, str],
) -> ExportSummary:
    entries = read_lookup(lookup_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = output_path.with_name(f".{output_path.name}.{os.getpid()}.tmp")
    hit_count = 0
    zero_taxid_count = 0
    environmental_hit_count = 0
    try:
        with (
            temporary_path.open("wb") as raw_handle,
            gzip.GzipFile(filename="", fileobj=raw_handle, mode="wb", mtime=0) as gzip_handle,
            io.TextIOWrapper(gzip_handle, encoding="utf-8", newline="") as text_handle,
        ):
            writer = csv.DictWriter(
                text_handle,
                fieldnames=OUTPUT_COLUMNS,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            for entry in entries:
                for source in sources:
                    headers = read_msa_headers(source.msa_dir / f"{entry.key}.a3m")
                    metadata = read_hit_metadata(
                        source.hit_dir / f"{entry.key}.tsv",
                        source.has_taxonomy,
                    )
                    for msa_rank, header in enumerate(headers, start=1):
                        target = header[0]
                        if not metadata[target]:
                            raise ValueError(
                                f"No exported metadata for {target} in query {entry.query_id}"
                            )
                        hit = matching_hit(header, metadata[target], entry.query_id)
                        row = {
                            "query_id": entry.query_id,
                            "query_index": entry.query_index,
                            "msa_file": (
                                f"{source.subdirectory}/{msa_filenames[entry.query_index]}"
                            ),
                            "combined_msa_file": msa_filenames[entry.query_index],
                            "target_id": target,
                            "source_database": source.source_database,
                            "taxid": hit["taxid"],
                            "pairing_eligible": int(source.has_taxonomy and int(hit["taxid"]) > 0),
                            "msa_rank": msa_rank,
                        }
                        row.update(
                            {column: hit[column] for column in OUTPUT_COLUMNS if column in hit}
                        )
                        writer.writerow(row)
                        hit_count += 1
                        zero_taxid_count += source.has_taxonomy and hit["taxid"] == "0"
                        environmental_hit_count += not source.has_taxonomy
        os.replace(temporary_path, output_path)
    except BaseException:
        temporary_path.unlink(missing_ok=True)
        raise
    return ExportSummary(len(entries), hit_count, zero_taxid_count, environmental_hit_count)


def publish_source_msas(
    lookup_path: Path,
    sources: list[SourceExport],
    output_dir: Path,
    msa_filenames: dict[int, str],
) -> None:
    entries = read_lookup(lookup_path)
    for source in sources:
        destination_dir = output_dir / source.subdirectory
        destination_dir.mkdir(parents=True, exist_ok=True)
        for entry in entries:
            destination = destination_dir / msa_filenames[entry.query_index]
            temporary_path = destination.with_name(f".{destination.name}.{os.getpid()}.tmp")
            try:
                shutil.copyfile(source.msa_dir / f"{entry.key}.a3m", temporary_path)
                os.replace(temporary_path, destination)
            finally:
                temporary_path.unlink(missing_ok=True)


def option_value(arguments: Sequence[str], option: str, default: str) -> str:
    for index, argument in enumerate(arguments):
        if argument == option:
            if index + 1 == len(arguments):
                raise ValueError(f"Missing value for {option}")
            return arguments[index + 1]
        if argument.startswith(f"{option}="):
            return argument.split("=", 1)[1]
    return default


def source_database_name(target_database: Path) -> str:
    name = target_database.name
    for suffix in (".idx", "_seq"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def taxonomy_target_database(
    target_database: Path,
    work_dir: Path,
    mmseqs: Path,
    runner: Callable[[Path, list[str | Path]], None],
) -> Path:
    mapping_path = Path(f"{target_database}_mapping")
    taxonomy_path = Path(f"{target_database}_taxonomy")
    if mapping_path.exists() and taxonomy_path.exists():
        return target_database
    if not target_database.name.endswith("_seq"):
        raise FileNotFoundError(f"Taxonomy files are missing for {target_database}")
    base_database = Path(str(target_database)[: -len("_seq")])
    mapping_path = Path(f"{base_database}_mapping")
    taxonomy_path = Path(f"{base_database}_taxonomy")
    if not mapping_path.exists() or not taxonomy_path.exists():
        raise FileNotFoundError(f"Taxonomy files are missing for {base_database}")
    alias = work_dir / "taxonomy_target"
    runner(mmseqs, ["lndb", target_database, alias])
    runner(mmseqs, ["lndb", Path(f"{target_database}_h"), Path(f"{alias}_h")])
    # ColabFold's base mapping uses expanded _seq keys, not representative .lookup keys.
    Path(f"{alias}_mapping").symlink_to(mapping_path)
    Path(f"{alias}_taxonomy").symlink_to(taxonomy_path)
    logging.getLogger(__name__).info(
        "Using expanded sequence database %s with taxonomy mapping %s",
        target_database,
        mapping_path,
    )
    return alias


class TaxonomyExporter:
    def __init__(
        self,
        original_runner: Callable[[Path, list[str | Path]], None],
        work_dir: Path,
    ):
        self.original_runner = original_runner
        self.work_dir = work_dir
        self.sources: dict[str, SourceExport] = {}

    def __call__(self, mmseqs: Path, parameters: list[str | Path]) -> None:
        self.original_runner(mmseqs, parameters)
        if parameters[0] != "result2msa":
            return
        query_database = Path(parameters[1])
        target_database = Path(parameters[2])
        result_database = Path(parameters[3])
        msa_database = Path(parameters[4])
        if msa_database.name not in SOURCE_DATABASES:
            return
        database_name, subdirectory, has_taxonomy = SOURCE_DATABASES[msa_database.name]
        if subdirectory in self.sources:
            raise RuntimeError(f"{database_name} result2msa output was captured more than once")
        if source_database_name(target_database) != database_name:
            raise ValueError(f"Unexpected target database for {msa_database}: {target_database}")
        source_work_dir = self.work_dir / subdirectory
        source_work_dir.mkdir()
        metadata_target = target_database
        if has_taxonomy:
            metadata_target = taxonomy_target_database(
                target_database,
                source_work_dir,
                mmseqs,
                self.original_runner,
            )
        lookup_path = Path(f"{query_database}.lookup")
        if not lookup_path.is_file():
            raise FileNotFoundError(f"MMseqs query lookup is missing: {lookup_path}")
        saved_lookup = self.work_dir / "qdb.lookup"
        if saved_lookup.exists() and saved_lookup.read_bytes() != lookup_path.read_bytes():
            raise ValueError("Query lookup differs between UniRef30 and environmental searches")
        shutil.copyfile(lookup_path, saved_lookup)
        hit_database = source_work_dir / "hits"
        hit_dir = source_work_dir / "hit_tsv"
        msa_dir = source_work_dir / "source_msa"
        hit_dir.mkdir()
        msa_dir.mkdir()
        threads = option_value([str(value) for value in parameters], "--threads", "1")
        db_load_mode = option_value(
            [str(value) for value in parameters],
            "--db-load-mode",
            "0",
        )
        self.original_runner(
            mmseqs,
            [
                "convertalis",
                query_database,
                metadata_target,
                result_database,
                hit_database,
                "--format-output",
                ",".join(CONVERTALIS_COLUMNS if has_taxonomy else ENVIRONMENTAL_COLUMNS),
                "--db-output",
                "1",
                "--db-load-mode",
                db_load_mode,
                "--threads",
                threads,
            ],
        )
        self.original_runner(
            mmseqs,
            [
                "unpackdb",
                hit_database,
                hit_dir,
                "--unpack-name-mode",
                "0",
                "--unpack-suffix",
                ".tsv",
                "--threads",
                threads,
            ],
        )
        self.original_runner(
            mmseqs,
            [
                "unpackdb",
                msa_database,
                msa_dir,
                "--unpack-name-mode",
                "0",
                "--unpack-suffix",
                ".a3m",
                "--threads",
                threads,
            ],
        )
        self.original_runner(mmseqs, ["rmdb", hit_database])
        self.sources[subdirectory] = SourceExport(
            database_name,
            subdirectory,
            has_taxonomy,
            hit_dir,
            msa_dir,
        )


def run(arguments: Sequence[str] | None = None) -> ExportSummary:
    parser = ArgumentParser()
    parser.add_argument("query", type=Path)
    parser.add_argument("database", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--hits-output", type=Path)
    parsed, colabfold_arguments = parser.parse_known_args(arguments)
    use_env = option_value(colabfold_arguments, "--use-env", "1")
    if use_env not in ("0", "1"):
        raise ValueError("--use-env must be 0 or 1")
    if option_value(colabfold_arguments, "--use-env-pairing", "0") != "0":
        raise ValueError("Environmental sequences are restricted to unpaired supplementation")
    if option_value(colabfold_arguments, "--pair-mode", "unpaired") != "unpaired":
        raise ValueError("--pair-mode unpaired is required for monomer searches")
    if option_value(colabfold_arguments, "--use-templates", "0") != "0":
        raise ValueError("Template search is not supported by this provenance export wrapper")
    if option_value(colabfold_arguments, "--unpack", "1") != "1":
        raise ValueError("--unpack 1 is required for loose A3M output")
    database_name = option_value(colabfold_arguments, "--db1", "uniref30_2302_db")
    if database_name != "uniref30_2302_db":
        raise ValueError("This export wrapper is pinned to uniref30_2302_db")
    if use_env == "1":
        environmental_database = option_value(
            colabfold_arguments,
            "--db3",
            "colabfold_envdb_202108_db",
        )
        if environmental_database != "colabfold_envdb_202108_db":
            raise ValueError("Environmental search is pinned to colabfold_envdb_202108_db")
        path = parsed.database / f"{environmental_database}.dbtype"
        if not path.is_file():
            raise FileNotFoundError(f"Required environmental database is missing: {path}")
    for suffix in ("_mapping", "_taxonomy"):
        path = parsed.database / f"{database_name}{suffix}"
        if not path.is_file():
            raise FileNotFoundError(f"Required UniRef30 taxonomy file is missing: {path}")
    parsed.output.mkdir(parents=True, exist_ok=True)
    output_path = parsed.hits_output or parsed.output / "homolog_hits.tsv.gz"
    search = import_module("colabfold.mmseqs.search")
    if version("colabfold") != "1.6.2":
        raise RuntimeError("This taxonomy export wrapper requires ColabFold 1.6.2")
    queries, is_complex = search.get_queries(parsed.query, None)
    if is_complex:
        raise ValueError("Taxonomy export currently requires monomer FASTA input")
    query_ids = [query[0].split()[0] for query in queries]
    if not query_ids or len(query_ids) != len(set(query_ids)):
        raise ValueError("Input FASTA must contain nonempty, unique protein identifiers")
    msa_filenames = {
        index: f"{search.safe_filename(query[0])}.a3m" for index, query in enumerate(queries)
    }
    if len(set(msa_filenames.values())) != len(msa_filenames):
        raise ValueError("Input FASTA headers produce colliding ColabFold A3M filenames")
    for msa_database_name in SOURCE_DATABASES:
        if (parsed.output / f"{msa_database_name}.dbtype").exists():
            raise FileExistsError(
                f"An unfinished {msa_database_name} database exists; use a fresh output directory"
            )
    work_dir = Path(tempfile.mkdtemp(prefix=".taxonomy_export_", dir=parsed.output))
    try:
        exporter = TaxonomyExporter(search.run_mmseqs, work_dir)
        original_runner = search.run_mmseqs
        original_arguments = sys.argv
        search.run_mmseqs = exporter
        sys.argv = [
            original_arguments[0],
            str(parsed.query),
            str(parsed.database),
            str(parsed.output),
            *colabfold_arguments,
        ]
        try:
            search.main()
        finally:
            search.run_mmseqs = original_runner
            sys.argv = original_arguments
        expected_sources = ["uniref30", "environmental"] if use_env == "1" else ["uniref30"]
        if set(exporter.sources) != set(expected_sources):
            raise RuntimeError(f"Expected captured MSA sources: {expected_sources}")
        sources = [exporter.sources[name] for name in expected_sources]
        publish_source_msas(
            work_dir / "qdb.lookup",
            sources,
            parsed.output,
            msa_filenames,
        )
        summary = write_hit_table(
            work_dir / "qdb.lookup",
            sources,
            output_path,
            msa_filenames,
        )
    except BaseException:
        logging.getLogger(__name__).error("Taxonomy export work files retained at %s", work_dir)
        raise
    shutil.rmtree(work_dir)
    logging.getLogger(__name__).info(
        "Exported %d UniRef30 and %d environmental hits for %d queries to %s; "
        "%d UniRef30 hits have TaxID 0",
        summary.hit_count - summary.environmental_hit_count,
        summary.environmental_hit_count,
        summary.query_count,
        output_path,
        summary.zero_taxid_count,
    )
    return summary


if __name__ == "__main__":
    run()
