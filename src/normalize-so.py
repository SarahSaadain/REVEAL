#!/usr/bin/env python3
"""
Normalize coverage in a .so file to single-copy gene (SCG) mean coverage.

Sequences whose names end with --scg-end are used to derive the normalization
factor. After normalization, coverage of 1.0 corresponds to single-copy depth.

Usage
-----
    REVEAL normalize --so sample.so --outfile sample.norm.so
    REVEAL normalize --so sample.so --scg-end _scg --outfile sample.norm.so

Authors
-------
    Robert Kofler
    Sarah Saadain
"""

import argparse
import logging
import sys
from pathlib import Path

from modules import NormFactor, SeqEntryReader, Writer, depth_class
from version import __version__

log = logging.getLogger(__name__)


def main():
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s"
    )

    parser = argparse.ArgumentParser(
        description="Normalize coverage in a .so file to single-copy gene mean coverage.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--so",
        required=True,
        type=Path,
        metavar="FILE",
        dest="seqentry",
        help="A sequence overview (.so) file.",
    )
    parser.add_argument(
        "--scg-end",
        type=str,
        default="_scg",
        metavar="STR",
        dest="scgend",
        help="Suffix that identifies single-copy-gene entries (default: _scg).",
    )
    parser.add_argument(
        "--end-distance",
        type=int,
        default=100,
        metavar="N",
        dest="enddist",
        help="Distance from sequence ends excluded before computing the normalization factor (default: 100).",
    )
    parser.add_argument(
        "--exclude-quantile",
        type=int,
        default=None,
        metavar="N",
        dest="quantile",
        help="Ignored; the factor is the median of window medians. Accepted so old command lines still run.",
    )
    parser.add_argument(
        "--window",
        type=int,
        default=250,
        metavar="N",
        help="Window size in bp: each SCG factor is the median of the mean depths of N bp windows. "
        "0 uses the plain median of per-position depths (old behaviour). (default: 250)",
    )
    parser.add_argument(
        "--min-depth",
        type=float,
        default=0.5,
        metavar="X",
        dest="mindepth",
        help="Reject the sample (exit 1, no normalized output) if its raw SCG depth is below X. "
        "0 disables the filter. (default: 0.5)",
    )
    parser.add_argument(
        "--outfile",
        "-o",
        type=Path,
        metavar="FILE",
        default=None,
        help="Output file in SO format; if omitted, output is written to stdout.",
    )
    parser.add_argument(
        "--report",
        type=Path,
        metavar="FILE",
        default=None,
        help="TSV with the raw SCG depth and its depth class, for REVEAL covstats --norm-report "
        "(default: <outfile>.report.tsv; not written when output goes to stdout).",
    )
    parser.add_argument(
        "--log-level",
        dest="loglevel",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
        help="Set the logging level (default: INFO).",
    )
    parser.add_argument(
        "--version", action="version", version=f"%(prog)s {__version__}"
    )

    args = parser.parse_args()
    logging.getLogger().setLevel(args.loglevel)

    # if no output file is provided, don't write log to screen, otherwise it will mess up the output
    if args.outfile is None:
        logging.getLogger().setLevel("ERROR")

    if args.quantile is not None:
        log.warning("--exclude-quantile has no effect on normalize and is ignored")

    if not args.seqentry.is_file():
        parser.error(f"File not found: {args.seqentry}")

    try:
        scgs = [
            se
            for se in SeqEntryReader(str(args.seqentry))
            if se.seqname.endswith(args.scgend)
        ]
        if len(scgs) == 0:
            raise Exception("Cannot normalize without single copy genes")
        normfactor, n_scg, zero_frac = NormFactor.computeNormStats(
            scgs, args.enddist, args.window
        )
        scg_depths = NormFactor.perScgDepths(scgs, args.enddist, args.window)[0]
        del scgs
    except Exception as e:
        log.error(str(e))
        sys.exit(1)

    dclass = depth_class(normfactor)
    spread_rows, scg_cv = NormFactor.scgSpread(scg_depths, normfactor)
    msg = f"SCG depth {normfactor:.2f}x ({dclass}) from {n_scg} SCGs (CV between SCGs {scg_cv:.2f}), {100 * zero_frac:.1f}% of SCG positions at zero depth"
    if dclass == "<1x":
        log.warning(
            msg + "; copy numbers are noisy per feature, see docs/validation.md"
        )
    else:
        log.info(msg)
    report = args.report or (
        Path(f"{args.outfile}.report.tsv") if args.outfile else None
    )
    if report:
        report.write_text(
            "scg_depth\tn_scg\tscg_zero_frac\tdepth_class\tscg_cv\n"
            f"{normfactor:.3f}\t{n_scg}\t{zero_frac:.4f}\t{dclass}\t{scg_cv:.4f}\n"
        )
        spread = report.with_name(
            report.name.removesuffix(".report.tsv") + ".scg_spread.tsv"
        )
        spread.write_text(
            "scg\tdepth\trelative_depth\n"
            + "".join(f"{n}\t{d:.3f}\t{r:.4f}\n" for n, d, r in spread_rows)
        )

    if normfactor < args.mindepth:
        log.error(
            f"Sample rejected: SCG depth {normfactor:.2f}x is below --min-depth {args.mindepth}x; "
            "copy numbers are not reliable (see docs/validation.md). Use --min-depth 0 to keep it."
        )
        sys.exit(1)

    with Writer(str(args.outfile) if args.outfile else None) as writer:
        for se in SeqEntryReader(str(args.seqentry)):
            writer.write(str(se.normalize(normfactor)))


if __name__ == "__main__":
    main()
