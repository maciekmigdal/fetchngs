#!/usr/bin/env python


import argparse
import csv
import logging
import sys
from itertools import chain
from pathlib import Path


logger = logging.getLogger()


def parse_args(args=None):
    Description = "Create samplesheet with FTP download links and md5ums from sample information obtained via 'sra_ids_to_runinfo.py' script."
    Epilog = "Example usage: python sra_runinfo_to_ftp.py <FILES_IN> <FILE_OUT>"

    parser = argparse.ArgumentParser(description=Description, epilog=Epilog)
    parser.add_argument(
        "files_in",
        metavar="FILES_IN",
        help="Comma-separated list of metadata file created from 'sra_ids_to_runinfo.py' script.",
    )
    parser.add_argument(
        "file_out",
        metavar="FILE_OUT",
        type=Path,
        help="Output file containing paths to download FastQ files along with their associated md5sums.",
    )
    parser.add_argument(
        "--r1-suffix",
        default=None,
        help="Suffix (before '.fastq.gz') of the ENA file to use as Read 1, e.g. '_2'. "
        "Needed for runs with more than two FastQ files (e.g. 10x: index + R1 + R2). "
        "Must be given together with --r2-suffix.",
    )
    parser.add_argument(
        "--r2-suffix",
        default=None,
        help="Suffix (before '.fastq.gz') of the ENA file to use as Read 2, e.g. '_3'.",
    )
    parser.add_argument(
        "-l",
        "--log-level",
        help="The desired log level (default WARNING).",
        choices=("CRITICAL", "ERROR", "WARNING", "INFO", "DEBUG"),
        default="WARNING",
    )
    return parser.parse_args(args)


def valid_fastq_extension(fastq):
    return fastq.endswith("fastq.gz")


def select_reads_by_suffix(row, r1_suffix, r2_suffix):
    """Pick the Read 1 / Read 2 file (and md5) from ENA's file list by their suffix.

    ENA lists every file of a run, e.g. SRRX_1.fastq.gz;SRRX_2.fastq.gz;SRRX_3.fastq.gz for a 10x
    run with an index read. Which of them are the biological reads depends on the dataset, so the
    submitter names them explicitly.
    """
    fq_files = row["fastq_ftp"].split(";")
    fq_md5 = row["fastq_md5"].split(";")
    if len(fq_files) != len(fq_md5):
        raise RuntimeError(f"Run {row['run_accession']}: {len(fq_files)} FastQ files but {len(fq_md5)} md5 sums.")
    picked = []
    for suffix in (r1_suffix, r2_suffix):
        hits = [i for i, f in enumerate(fq_files) if f.endswith(f"{suffix}.fastq.gz")]
        if len(hits) != 1:
            raise RuntimeError(
                f"Run {row['run_accession']}: expected exactly one file ending '{suffix}.fastq.gz', "
                f"found {len(hits)} in {fq_files}."
            )
        picked.append(hits[0])
    return [fq_files[i] for i in picked], [fq_md5[i] for i in picked]


def parse_sra_runinfo(file_in, r1_suffix=None, r2_suffix=None):
    runinfo = {}
    columns = [
        "run_accession",
        "experiment_accession",
        "library_layout",
        "fastq_ftp",
        "fastq_md5",
    ]
    extensions = [
        "fastq_1",
        "fastq_2",
        "md5_1",
        "md5_2",
        "single_end",
    ]
    with open(file_in, "r", newline="") as fin:
        reader = csv.DictReader(fin, delimiter="\t", skipinitialspace=True)
        header = list(reader.fieldnames)
        if missing := frozenset(columns).difference(frozenset(header)):
            logger.critical(f"The following expected columns are missing from {file_in}: " f"{', '.join(missing)}.")
            sys.exit(1)
        for row in reader:
            db_id = row["experiment_accession"]
            if row["fastq_ftp"]:
                if r1_suffix:
                    fq_files, fq_md5 = select_reads_by_suffix(row, r1_suffix, r2_suffix)
                else:
                    fq_files = row["fastq_ftp"].split(";")[-2:]
                    fq_md5 = row["fastq_md5"].split(";")[-2:]
                if r1_suffix:
                    # Explicitly selected reads: the names are not _1/_2, so skip that check.
                    sample = {
                        "fastq_1": fq_files[0],
                        "fastq_2": fq_files[1],
                        "md5_1": fq_md5[0],
                        "md5_2": fq_md5[1],
                        "single_end": "false",
                    }
                elif len(fq_files) == 1:
                    assert fq_files[0].endswith(".fastq.gz"), f"Unexpected FastQ file format {file_in.name}."
                    if row["library_layout"] != "SINGLE":
                        logger.warning(f"The library layout '{row['library_layout']}' should be " f"'SINGLE'.")
                    sample = {
                        "fastq_1": fq_files[0],
                        "fastq_2": None,
                        "md5_1": fq_md5[0],
                        "md5_2": None,
                        "single_end": "true",
                    }
                elif len(fq_files) == 2:
                    assert fq_files[0].endswith("_1.fastq.gz"), f"Unexpected FastQ file format {file_in.name}."
                    assert fq_files[1].endswith("_2.fastq.gz"), f"Unexpected FastQ file format {file_in.name}."
                    if row["library_layout"] != "PAIRED":
                        logger.warning(f"The library layout '{row['library_layout']}' should be " f"'PAIRED'.")
                    sample = {
                        "fastq_1": fq_files[0],
                        "fastq_2": fq_files[1],
                        "md5_1": fq_md5[0],
                        "md5_2": fq_md5[1],
                        "single_end": "false",
                    }
                else:
                    raise RuntimeError(f"Unexpected number of FastQ files: {fq_files}.")
            else:
                # In some instances, FTP links don't exist for FastQ files.
                # These have to be downloaded with the run accession using sra-tools.
                sample = dict.fromkeys(extensions, None)
                if row["library_layout"] == "SINGLE":
                    sample["single_end"] = "true"
                elif row["library_layout"] == "PAIRED":
                    sample["single_end"] = "false"

            sample.update(row)
            if db_id not in runinfo:
                runinfo[db_id] = [sample]
            else:
                if sample in runinfo[db_id]:
                    logger.error(
                        f"Input run info file contains duplicate rows!\n" f"{', '.join([row[col] for col in header])}"
                    )
                else:
                    runinfo[db_id].append(sample)

    return runinfo, header + extensions


def sra_runinfo_to_ftp(files_in, file_out, r1_suffix=None, r2_suffix=None):
    samplesheet = {}
    header = []
    for file_in in files_in:
        runinfo, sample_header = parse_sra_runinfo(file_in, r1_suffix, r2_suffix)
        header.append(sample_header)
        for db_id, rows in runinfo.items():
            if db_id not in samplesheet:
                samplesheet[db_id] = rows
            else:
                logger.warning(f"Duplicate sample identifier found!\nID: '{db_id}'")

    # Create a combined header from all input files.
    combined_header = header[0] + list(set().union(chain.from_iterable(header)).difference(header[0]))
    combined_header.insert(0, "id")

    # Write samplesheet with paths to FastQ files and md5 sums.
    if samplesheet:
        with file_out.open("w", newline="") as fout:
            writer = csv.DictWriter(fout, fieldnames=combined_header, delimiter="\t")
            writer.writeheader()
            for db_id in sorted(samplesheet):
                for idx, row in enumerate(samplesheet[db_id], start=1):
                    row["id"] = f"{db_id}"
                    if "run_accession" in row:
                        row["id"] = f"{db_id}_{row['run_accession']}"
                    writer.writerow(row)


def main(args=None):
    args = parse_args(args)
    logging.basicConfig(level=args.log_level, format="[%(levelname)s] %(message)s")
    files = [Path(x.strip()) for x in args.files_in.split(",")]
    for path in files:
        if not path.is_file():
            logger.critical(f"The given input file {path} was not found!")
            sys.exit(1)
    if bool(args.r1_suffix) != bool(args.r2_suffix):
        logger.critical("--r1-suffix and --r2-suffix must be given together.")
        sys.exit(1)
    args.file_out.parent.mkdir(parents=True, exist_ok=True)
    sra_runinfo_to_ftp(files, args.file_out, args.r1_suffix, args.r2_suffix)


if __name__ == "__main__":
    sys.exit(main())
