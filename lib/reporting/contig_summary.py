"""Generate CZID-based contig summary metrics"""

import argparse
import csv
import json
import logging
import math
from pathlib import Path
import tempfile

from mngs_report_utils import LINEAGE_FORMAT, taxonkit_annotations


RANKS = ("species", "genus", "family", "order", "class", "phylum", "kingdom", "superkingdom")
M8_FIELDS = ((1, "Accession"), (2, "Percentage Identity"), (3, "Alignment Length"),
             (4, "Number of mismatches"), (10, "E-value"), (11, "Bitscore"))
AUDIT_FIELDS = ("contig_name", "count_type", "original_tax_id", "resolved_tax_id", "status")


def columns(technology):
    fields = ["contig_name", "read_count"]
    if technology == "long-read":
        fields.append("base_count")
    fields += ["contig_length", "contig_coverage"]
    for db in ("NT", "NR"):
        fields += [db + "." + rank + "_name" for rank in RANKS]
        fields += [db + "." + label for _, label in M8_FIELDS]
    return fields


def load_counts(path):
    with open(path) as source:
        counts = json.load(source)
    if not isinstance(counts, dict):
        raise ValueError("Expected contig counts object: {}".format(path))
    for name, value in counts.items():
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            raise ValueError("Invalid count for {} in {}".format(name, path))
    return counts


def eligible_contigs(path, counts, minimum):
    # Preserve the full header and FASTA order, as the platform loader did
    # Sequences need not be retained in memory for this report
    names, seen = [], set()
    with open(path) as source:
        for line in source:
            if line.startswith(">"):
                name = line[1:].rstrip()
                if not name or name in seen:
                    raise ValueError("Empty or duplicate contig header: {!r}".format(name))
                seen.add(name)
                if counts.get(name, 0) >= minimum:
                    names.append(name)
            elif line.strip() and not line.startswith(";") and not seen:
                raise ValueError("Sequence before FASTA header in {}".format(path))
    return names


def assignments(path, wanted):
    with open(path) as source:
        summary = json.load(source)
    result = {}
    for entry in summary:
        db = entry["count_type"]
        if db not in ("NT", "NR") or int(entry["tax_level"]) != 1:
            continue
        taxid = int(entry["taxid"])
        for name in entry["contig_counts"]:
            if name not in wanted:
                continue
            key = (name, db)
            if key in result and result[key] != taxid:
                logging.warning("Conflicting species assignments for %s (%s): replacing %s with %s "
                                "(CZ ID last-entry behavior)", name, db, result[key], taxid)
            result[key] = taxid
    return result


def m8_mapping(path, wanted):
    result = {}
    with open(path) as source:
        for number, line in enumerate(source, 1):
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] not in wanted:
                continue
            if len(fields) < 12:
                raise ValueError("Expected 12 M8 fields at {}:{}".format(path, number))
            for index in (2, 3, 4, 10, 11):
                if not math.isfinite(float(fields[index])):
                    raise ValueError("Non-finite M8 metric at {}:{}".format(path, number))
            result[fields[0]] = fields
    return result


def write_summary(output_csv, technology, contigs_fasta, contig_stats, contig_summary,
                  nt_m8, nr_m8, taxonomy_files, taxonomy_date, contig_base_counts=None,
                  taxonkit="taxonkit", threads=4):
    if technology not in ("short-read", "long-read"):
        raise ValueError("Unsupported technology: {}".format(technology))
    if technology == "long-read" and not contig_base_counts:
        raise ValueError("Long-read summaries require contig base counts")
    required = {name + ".dmp" for name in ("nodes", "names", "merged", "delnodes")}
    if not taxonomy_date or set(taxonomy_files) != required or not all(taxonomy_files.values()):
        raise ValueError("Supply the four taxonomy files and snapshot date")
    counts = load_counts(contig_stats)
    bases = load_counts(contig_base_counts) if technology == "long-read" else {}
    names = eligible_contigs(contigs_fasta, counts, 1 if technology == "long-read" else 4)
    wanted = set(names)
    taxids = assignments(contig_summary, wanted)
    hits = {"NT": m8_mapping(nt_m8, wanted), "NR": m8_mapping(nr_m8, wanted)}
    metadata, annotations = taxonkit_annotations(
        {taxid for taxid in taxids.values() if taxid > 0}, taxonomy_files,
        taxonomy_date, taxonkit, threads, include_rank_names=True)
    metadata.update({
        "schema_version": 1, "report_type": "contig_summary", "technology": technology,
        "rank_name_format": LINEAGE_FORMAT + ";{kingdom}",
        "superkingdom_name_source": "domain|acellular root|superkingdom",
        "metric_compatibility": "czid-web@7dc9d0a1e0d46fc618abf2ff26e78d286c912761",
        "alignment_selection": "last M8 row per contig, independently for NT and NR",
        "contig_length_and_coverage_source": "underscore-delimited header fields 4 and 6",
        "contig_count": len(names),
    })
    # Literal rank-name cells use CSV quoting, unlike the escaped lineage string
    metadata.pop("lineage_escaping", None)
    destination = Path(output_csv)
    with tempfile.TemporaryDirectory(prefix="contig-summary-", dir=destination.parent) as work:
        report = Path(work) / "report.csv"
        audit = Path(work) / "audit.csv"
        provenance = Path(work) / "metadata.json"
        with report.open("w", newline="") as out, audit.open("w", newline="") as audit_out:
            writer = csv.DictWriter(out, fieldnames=columns(technology))
            auditor = csv.DictWriter(audit_out, fieldnames=AUDIT_FIELDS)
            auditor.writeheader()
            if names:
                writer.writeheader()  # Match the platform's zero-byte no-contig CSV
            for name in names:
                parts = name.split("_")
                row = {"contig_name": name, "read_count": counts[name],
                       "contig_length": parts[3] if len(parts) > 3 else "",
                       "contig_coverage": parts[5] if len(parts) > 5 else ""}
                if technology == "long-read":
                    row["base_count"] = bases.get(name, 0)
                for db in ("NT", "NR"):
                    taxid = taxids.get((name, db))
                    annotation = annotations.get(taxid, {})
                    status = ("unassigned" if taxid is None else "synthetic" if taxid < 0
                              else annotation.get("status", "unknown"))
                    if status in ("current", "merged"):
                        for rank in RANKS:
                            row[db + "." + rank + "_name"] = annotation["rank_names"].get(rank, "")
                    hit = hits[db].get(name)
                    if hit:
                        row.update({db + "." + label: hit[index] for index, label in M8_FIELDS})
                    auditor.writerow(dict(zip(AUDIT_FIELDS, (
                        name, db, taxid, annotation.get("resolved_tax_id"), status))))
                writer.writerow(row)
        provenance.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")
        # No final artifacts are written until parsing and generation succeed.
        audit.replace(str(destination) + ".taxonomy.csv")
        provenance.replace(str(destination) + ".taxonomy.json")
        report.replace(destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_csv")
    parser.add_argument("--technology", choices=("short-read", "long-read"), required=True)
    for name in ("contigs-fasta", "contig-stats", "contig-summary", "nt-m8", "nr-m8", "taxonomy-date"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--contig-base-counts")
    for name in ("nodes", "names", "merged", "delnodes"):
        parser.add_argument("--taxonomy-" + name, required=True)
    parser.add_argument("--taxonkit", default="taxonkit")
    parser.add_argument("--threads", type=int, default=4)
    args = vars(parser.parse_args())
    args["taxonomy_files"] = {name + ".dmp": args.pop("taxonomy_" + name)
                              for name in ("nodes", "names", "merged", "delnodes")}
    write_summary(**args)


if __name__ == "__main__":
    main()
