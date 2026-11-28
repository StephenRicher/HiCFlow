#!/usr/bin/env python3

import argparse
import fileinput
import os
from pathlib import Path


def main():
    epilog = "Stephen Richer, University of Bath, Bath, UK (sr467@bath.ac.uk)"

    parser = argparse.ArgumentParser(
        prog="generate_config",
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        epilog=epilog,
    )

    parser.set_defaults(function=make_config)

    parser.add_argument(
        "--insulation",
        help='Insulation score outputs of hicFindTADs (ending "tad_score.bm").',
    )
    parser.add_argument(
        "--tads",
        default=[],
        help='TAD scores in ".links" format.',
    )
    parser.add_argument(
        "--loops",
        nargs="*",
        default=[],
        help="Loop output.",
    )
    parser.add_argument(
        "--links",
        nargs=2,
        default=[],
        help="Plot two links files, up in diffTAD and down in diffTAD.",
    )
    parser.add_argument(
        "--matrix",
        help="Hi-C matrix.",
    )
    parser.add_argument(
        "--log",
        default=False,
        action="store_true",
        help="Log transform matrix counts.",
    )
    parser.add_argument(
        "--compare",
        default=False,
        action="store_true",
        help="Generate an INI file for a Hi-C comparison.",
    )
    parser.add_argument(
        "--plain",
        default=False,
        action="store_true",
        help="Ignore insulation, loops, TADs and differential links.",
    )
    parser.add_argument(
        "--track",
        metavar="TYPE,TITLE,FILE,SIZE",
        default=[],
        type=commaPair,
        action="append",
        help=(
            "Add an ordered genomic track as TYPE,TITLE,FILE,SIZE. "
            "TYPE must be 'bigwig' or 'bed'. Call multiple times to add "
            "tracks in plotting order."
        ),
    )
    parser.add_argument(
        "--bigWig",
        metavar="TITLE,FILE,SIZE",
        default=[],
        type=commaPair,
        action="append",
        help=(
            "Add a legacy BigWig track as TITLE,FILE,SIZE. "
            "Call multiple times to add more files."
        ),
    )
    parser.add_argument(
        "--rgbBed",
        metavar="TITLE,FILE,SIZE",
        default=[],
        type=commaPair,
        action="append",
        help=(
            "Add an RGB BED track as TITLE,FILE,SIZE. "
            "Call multiple times to add more files."
        ),
    )
    parser.add_argument(
        "--bed",
        metavar="TITLE,FILE,SIZE",
        default=[],
        type=commaPair,
        action="append",
        help=(
            "Add a legacy BED track as TITLE,FILE,SIZE. "
            "Call multiple times to add more files."
        ),
    )
    parser.add_argument(
        "--genes",
        metavar="TITLE,FILE,SIZE",
        default=[],
        type=commaPair,
        action="append",
        help=(
            "Add a gene annotation track as TITLE,FILE,SIZE. "
            "Call multiple times to add more files."
        ),
    )
    parser.add_argument(
        "--CScore",
        nargs="*",
        default=[],
        help="BED files containing Cscore values.",
    )
    parser.add_argument(
        "--SNPdensity",
        help="BED file containing SNP density per interval.",
    )
    parser.add_argument(
        "--ratioScore",
        help="BED file containing ratio scores.",
    )
    parser.add_argument(
        "--depth",
        type=int,
        default=1_000_000,
        help="Hi-C matrix plotting depth.",
    )
    parser.add_argument(
        "--colourmap",
        default="Purples",
        help="Matplotlib colour map used for the heatmap.",
    )
    parser.add_argument(
        "--vMin",
        type=float,
        help="Minimum score value for Hi-C matrices.",
    )
    parser.add_argument(
        "--vMax",
        type=float,
        help="Maximum score value for Hi-C matrices.",
    )
    parser.add_argument(
        "--vLines",
        help="BED file containing positions for vertical lines.",
    )
    parser.add_argument(
        "--tmpLinks",
        default=".tmp.merged.links",
        help="Temporary links file used to handle loop plotting overlays.",
    )
    parser.add_argument(
        "--removeXAxis",
        default=False,
        action="store_true",
        help="Do not plot an x-axis coordinate track.",
    )
    parser.add_argument(
        "--height",
        type=float,
        default=1,
        help="Default height of BED tracks.",
    )
    parser.add_argument(
        "--geneLabelFontSize",
        type=int,
        default=10,
        help="Font size for gene labels.",
    )
    parser.add_argument(
        "--maxLabels",
        type=int,
        default=60,
        help="Maximum labels to write on each gene track.",
    )

    args = parser.parse_args()
    function = args.function
    args_dict = vars(args)
    args_dict.pop("function")

    return function(**args_dict)


def commaPair(value):
    """Split a comma-separated value and return a tuple."""

    return tuple(part.strip() for part in value.split(","))


def make_config(
    insulation,
    matrix,
    log,
    tads,
    loops,
    SNPdensity,
    bigWig,
    compare,
    rgbBed,
    bed,
    track,
    height,
    depth,
    colourmap,
    vMin,
    vMax,
    geneLabelFontSize,
    genes,
    plain,
    vLines,
    links,
    CScore,
    tmpLinks,
    removeXAxis,
    ratioScore,
    maxLabels,
):
    if plain:
        loops = []
        tads = []
        insulation = None
        links = []
        vLines = None

    print("[spacer]")

    if notEmpty(matrix):
        write_matrix(
            matrix,
            cmap=colourmap,
            depth=depth,
            vMin=vMin,
            vMax=vMax,
            log=log,
        )

    for index, loop in enumerate(loops):
        if notEmpty(loop):
            write_loops(loop, i=index, compare=compare)

    if notEmpty(tads):
        writeRGBBed(
            tads,
            title="TADs",
            height=2,
            display="stacked",
        )
        print("[spacer]")

    if notEmpty(insulation):
        writeInsulation(insulation)
        print("[spacer]")

    write_links_tracks(links, tmpLinks)

    for title, file, customheight in genes:
        if notEmpty(file):
            writeGenes(
                file=file,
                title=title,
                maxLabels=maxLabels,
                fontSize=geneLabelFontSize,
                height=customheight,
            )
            print("[spacer]")

    for index, cscore in enumerate(CScore):
        if notEmpty(cscore):
            writeColourBed(
                cscore,
                title=setCscoreTitle(index, CScore),
                height=height,
                minV=-1,
                maxV=1,
                cmap="bwr",
            )
            print("[spacer]")

    if notEmpty(SNPdensity):
        writeColourBed(
            SNPdensity,
            title="SNP Density",
            height=height,
            minV=0,
            maxV=1,
            cmap="binary",
        )
        print("[spacer]")

    if notEmpty(ratioScore):
        writeColourBed(
            ratioScore,
            title="Ratio Score",
            height=height,
            minV=0,
            maxV=0.5,
            cmap="binary",
        )
        print("[spacer]")

    for title, file, customheight in rgbBed:
        if notEmpty(file):
            writeRGBBed(
                file,
                title=title,
                height=customheight,
            )
            print("[spacer]")

    for track_type, title, file, customheight in track:
        if notEmpty(file):
            write_ordered_track(
                track_type=track_type,
                title=title,
                file=file,
                height=customheight,
            )
            print("[spacer]")

    # Retained for backwards compatibility with existing direct invocations.
    for title, file, customheight in bed:
        if notEmpty(file):
            writeCollapsedBed(
                file,
                title=title,
                height=customheight,
            )
            print("[spacer]")

    # Retained for backwards compatibility with existing direct invocations.
    for title, file, customheight in bigWig:
        if notEmpty(file):
            write_bigwig(
                file=file,
                title=title,
                type=bigwig_file_type(file),
                height=customheight,
            )
            print("[spacer]")

    print("# End Sample Specific")

    if not removeXAxis:
        print("[x-axis]")

    if notEmpty(vLines):
        writeVlines(vLines)


def write_links_tracks(links, tmpLinks):
    valid_links = [link for link in links if notEmpty(link)]

    if not valid_links:
        return

    with open(tmpLinks, "w") as output_handle, fileinput.input(valid_links) as input_handle:
        for line in input_handle:
            output_handle.write(line)

    writeLinks(tmpLinks, 0)

    for index, link in enumerate(valid_links, 1):
        writeLinks(link, index)

    print("[spacer]")


def write_ordered_track(track_type, title, file, height):
    normalised_type = track_type.lower()

    if normalised_type == "bigwig":
        write_bigwig(
            file=file,
            title=title,
            type=bigwig_file_type(file),
            height=height,
        )
        return

    if normalised_type == "bed":
        writeCollapsedBed(
            file,
            title=title,
            height=height,
        )
        return

    raise ValueError(
        f"Unsupported genomic track type '{track_type}'. "
        "Expected 'bigwig' or 'bed'."
    )


def bigwig_file_type(file):
    return "bedgraph" if file.lower().endswith(".bedgraph") else "bigwig"


def notEmpty(path):
    if not isinstance(path, str):
        return False

    return os.path.exists(path) and os.path.getsize(path) > 0


def write_matrix(
    matrix,
    cmap="Purples",
    depth=1_000_000,
    vMin=None,
    vMax=None,
    log=False,
    height=None,
):
    config = [
        "[Matrix]",
        f"file = {matrix}",
        f"depth = {depth}",
        f"colormap = {cmap}",
        "show_masked_bins = true",
        "file_type = hic_matrix",
    ]

    if log:
        config.append("transform = log1p")

    if vMin is not None:
        config.append(f"min_value = {vMin}")

    if vMax is not None:
        config.append(f"max_value = {vMax}")

    print(*config, sep="\n")


def write_loops(loops, i, compare=False):
    colours = ["Reds", "Blues"]
    colour = colours[i] if compare else "#FF000080"

    print(
        "[Loops]",
        f"file = {loops}",
        "links_type = loops",
        "line_style = solid",
        f"color = {colour}",
        "overlay_previous = share-y",
        "file_type = links",
        "line_width = 5",
        sep="\n",
    )


def writeLinks(links, i):
    colours = {0: "white", 1: "Reds", 2: "Blues"}
    alpha = 0 if i == 0 else 1
    overlay = "no" if i == 0 else "share-y"

    print(
        "[Links]",
        f"file = {links}",
        sep="\n",
    )

    if i == 0:
        print("title = Loops")

    print(
        "links_type = arcs",
        "line_style = solid",
        f"color = {colours[i]}",
        "height = 3",
        f"alpha = {alpha}",
        "compact_arcs_level = 0",
        "file_type = links",
        f"overlay_previous = {overlay}",
        sep="\n",
    )


def writeTADs(tads, colour):
    print(
        "[Tads]",
        f"file = {tads}",
        "file_type = bed",
        "display = triangles",
        f"border_color = {colour}",
        "color = none",
        "overlay_previous = share-y",
        "line_width = 1",
        sep="\n",
    )


def writeInsulation(insulation):
    print(
        "[Bedgraph matrix]",
        f"file = {insulation}",
        "title = Insulation",
        "height = 3",
        "file_type = bedgraph_matrix",
        "type = lines",
        "overlay_previous = no",
        sep="\n",
    )


def write_bigwig(
    file,
    title,
    height,
    alpha=1,
    colour="#33a02c",
    type="bigwig",
    overlay="no",
):
    print(
        f"[{type} - {title}]",
        f"file = {file}",
        f"title = {title}",
        f"color = {colour}",
        f"alpha = {alpha}",
        f"height = {height}",
        "nans_to_zeros = True",
        "show_data_range = true",
        f"file_type = {type}",
        f"overlay_previous = {overlay}",
        sep="\n",
    )


def writeGenes(file, title, height, style="UCSC", fontSize=10, maxLabels=60):
    lineWidth = 1 if file.endswith(".bed12") else 0.5
    title = "" if title == "Genes" else title

    print(
        "[rgb BED]",
        f"file = {file}",
        f"title = {title}",
        "color = bed_rgb",
        "color_utr = bed_rgb",
        "color_backbone = bed_rgb",
        "border_color = bed_rgb",
        f"line_width = {lineWidth}",
        f"style = {style}",
        f"max_labels = {maxLabels}",
        "arrow_interval = 10",
        "all_labels_inside = True",
        f"fontsize = {fontSize}",
        f"height = {height}",
        "file_type = bed",
        "labels = true",
        sep="\n",
    )


def writeVlines(bed):
    print(
        "[vlines]",
        f"file = {bed}",
        "type = vlines",
        sep="\n",
    )


def writeRGBBed(bed, title, height=1.5, display="collapsed"):
    width = 0 if display == "stacked" else 0.5

    print(
        "[rgb BED]",
        f"file = {bed}",
        f"title = {title}",
        "labels = false",
        "color = bed_rgb",
        "border_color = black",
        f"line_width = {width}",
        "fontsize = 0",
        f"height = {height}",
        f"display = {display}",
        sep="\n",
    )


def writeColourBed(
    bed,
    title,
    height=1.5,
    minV=-1,
    maxV=1,
    cmap="bwr",
    border_color="none",
):
    print(
        f"[{title}]",
        f"file = {bed}",
        f"title = {title}",
        "labels = false",
        f"color = {cmap}",
        f"border_color = {border_color}",
        f"min_value = {minV}",
        f"max_value = {maxV}",
        "line_width = 0",
        "fontsize = 0",
        f"height = {height}",
        "display = collapsed",
        sep="\n",
    )


def writeCollapsedBed(bed, title="", height=1.5):
    print(
        f"[BED - {title}]",
        f"file = {bed}",
        f"title = {title}",
        "labels = false",
        "color = darkgray",
        "border_color = darkgray",
        "fontsize = 0",
        f"height = {height}",
        "line_width = 0.5",
        "display = collapsed",
        "file_type = bed",
        sep="\n",
    )


def setCscoreTitle(i, cscore):
    if len(cscore) == 1:
        return "Cscore"

    if len(cscore) == 2:
        return "Cscore (A1)" if i == 0 else "Cscore (A2)"

    if i == 0:
        return "Cscore (Full)"

    if i == 1:
        return "A1"

    return "A2"


if __name__ == "__main__":
    main()
