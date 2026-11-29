#!/usr/bin/env python3

"""Convert GENCODE GFF3 gene annotations to BED12."""

import argparse
import gzip
from pathlib import Path
from urllib.parse import unquote


def parse_attributes(value: str) -> dict[str, str]:
    """Parse GFF3 attributes."""

    return {
        key: unquote(attribute_value)
        for attribute in value.strip().split(";")
        if "=" in attribute
        for key, attribute_value in [attribute.split("=", 1)]
    }


def open_annotation(path: Path):
    """Open plain-text or gzip-compressed annotation."""

    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def prepare_genes(annotation: Path, output: Path) -> None:
    """Write one BED12 entry per GENCODE gene."""

    with open_annotation(annotation) as input_handle, output.open("w", encoding="utf-8") as output_handle:
        for line in input_handle:
            if line.startswith("#"):
                continue

            fields = line.rstrip().split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue

            chromosome, _, _, start, end, _, strand, _, attributes_string = fields
            attributes = parse_attributes(attributes_string)

            gene_name = attributes.get("gene_name") or attributes.get("gene_id")
            if not gene_name:
                continue

            start = int(start) - 1
            end = int(end)
            block_size = end - start

            output_handle.write(
                f"{chromosome}\t{start}\t{end}\t{gene_name}\t0\t{strand}\t"
                f"{start}\t{end}\t0\t1\t{block_size}\t0\n"
            )


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("annotation", type=Path)
    parser.add_argument("output", type=Path)
    return parser.parse_args()


def main() -> None:
    """Prepare gene annotations."""

    args = parse_args()
    prepare_genes(args.annotation, args.output)


if __name__ == "__main__":
    main()
