#!/usr/bin/env python3

"""Convert a square NumPy contact matrix to HiCExplorer HDF5 format."""

import argparse
from pathlib import Path

import numpy as np
from hicmatrix.lib import MatrixFileHandler
from scipy.sparse import csr_matrix


def convert_matrix(
    input_path: Path,
    output_path: Path,
    chromosome: str,
    window_start: int,
    window_size: int,
) -> None:
    matrix = np.load(input_path)

    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError(f"Expected a square 2D matrix, found shape {matrix.shape}")

    n_bins = matrix.shape[0]
    if window_size % n_bins != 0:
        raise ValueError(
            f"Window size {window_size} is not divisible by matrix size {n_bins}"
        )

    bin_size = window_size // n_bins
    cut_intervals = [
        (
            chromosome,
            window_start + index * bin_size,
            window_start + (index + 1) * bin_size,
            1.0,
        )
        for index in range(n_bins)
    ]

    matrix = np.asarray(matrix, dtype=np.float64)
    matrix[~np.isfinite(matrix)] = 0

    handler = MatrixFileHandler(
        pFileType="h5",
        pMatrixFile=str(output_path),
    )
    handler.set_matrix_variables(
        pMatrix=csr_matrix(matrix),
        pCutIntervals=cut_intervals,
        pNanBins=[],
        pCorrectionFactors=None,
        pDistanceCounts=None,
    )
    handler.save(
        pName=str(output_path),
        pSymmetric=True,
        pApplyCorrection=False,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Input NumPy matrix.")
    parser.add_argument("output", type=Path, help="Output HiCExplorer HDF5 matrix.")
    parser.add_argument("--chromosome", required=True)
    parser.add_argument("--window-start", required=True, type=int)
    parser.add_argument("--window-size", required=True, type=int)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    convert_matrix(
        input_path=args.input,
        output_path=args.output,
        chromosome=args.chromosome,
        window_start=args.window_start,
        window_size=args.window_size,
    )


if __name__ == "__main__":
    main()
