#!/usr/bin/env python3

"""Score loops using signed values from a Hi-C subtraction matrix."""

import argparse
from typing import Sequence
from pathlib import Path

import numpy as np
import pandas as pd
from hicmatrix import HiCMatrix as hm


LOOP_COLUMNS = [
    "chrom1",
    "start1",
    "end1",
    "chrom2",
    "start2",
    "end2",
]

OUTPUT_COLUMNS = [*LOOP_COLUMNS, "score"]


def read_loops(paths: Sequence[Path]) -> pd.DataFrame:
    """Read, combine and deduplicate intra-chromosomal loops."""

    frames = [
        pd.read_csv(
            path,
            sep="\t",
            comment="#",
            header=None,
            usecols=range(6),
            names=LOOP_COLUMNS,
            dtype={
                "chrom1": str,
                "start1": int,
                "end1": int,
                "chrom2": str,
                "start2": int,
                "end2": int,
            },
        )
        for path in paths
        if path.stat().st_size
    ]

    if not frames:
        return pd.DataFrame(columns=LOOP_COLUMNS)

    loops = pd.concat(frames, ignore_index=True)
    loops = loops.loc[loops["chrom1"] == loops["chrom2"]]
    return loops.drop_duplicates(subset=LOOP_COLUMNS).reset_index(drop=True)


def score_loop(loop: pd.Series, matrix: hm.hiCMatrix) -> float:
    """Return the signed mean subtraction score around one loop."""

    indices1 = matrix.getRegionBinRange(
        loop["chrom1"],
        int(loop["start1"]),
        int(loop["end1"]),
    )
    indices2 = matrix.getRegionBinRange(
        loop["chrom2"],
        int(loop["start2"]),
        int(loop["end2"]),
    )

    if indices1 is None or indices2 is None:
        return np.nan

    start1, end1 = indices1
    start2, end2 = indices2

    values = matrix.matrix[
        max(0, start1 - 1):end1 + 1,
        max(0, start2 - 1):end2 + 1,
    ].toarray()

    if values.size == 0:
        return np.nan

    return float(values.mean())


def score_loop_diff(loops: Sequence[Path], matrix_path: Path, output: Path) -> None:
    """Write loops with signed subtraction scores scaled to -1 to 1."""

    output.unlink(missing_ok=True)
    loop_data = read_loops(loops)

    if loop_data.empty:
        output.touch()
        return

    matrix = hm.hiCMatrix(str(matrix_path))
    chromosomes = set(matrix.getChrNames())

    loop_data = loop_data.loc[
        loop_data["chrom1"].isin(chromosomes)
        & loop_data["chrom2"].isin(chromosomes)
    ].copy()

    if loop_data.empty:
        output.touch()
        return

    loop_data["score"] = loop_data.apply(
        score_loop,
        axis=1,
        args=(matrix,),
    )
    loop_data = loop_data.dropna(subset=["score"])

    if loop_data.empty:
        output.touch()
        return

    max_absolute_score = loop_data["score"].abs().max()
    if max_absolute_score > 0:
        loop_data["score"] = loop_data["score"] / max_absolute_score

    loop_data[OUTPUT_COLUMNS].to_csv(
        output,
        sep="\t",
        header=False,
        index=False,
    )


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "loops",
        type=Path,
        nargs="+",
        help="Loop files in six-column BEDPE format.",
    )
    parser.add_argument(
        "--matrix",
        type=Path,
        required=True,
        help="Hi-C subtraction matrix in HDF5 format.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Output links file containing signed scores in column seven.",
    )
    return parser.parse_args()


def main() -> None:
    """Run differential-loop scoring."""

    args = parse_args()
    score_loop_diff(
        loops=args.loops,
        matrix_path=args.matrix,
        output=args.output,
    )


if __name__ == "__main__":
    main()
