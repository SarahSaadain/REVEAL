#!/usr/bin/env python3
"""
Estimate average coverage statistics for each entry in a .so file.

Average coverage corresponds to copy number when the input has been
normalized to single-copy gene depth (see REVEAL normalize).

Usage
-----
    REVEAL estimate --so sample.norm.so
    REVEAL estimate --so sample.norm.so --outfile sample.estimate.tsv

Authors
-------
    Robert Kofler
    Sarah Saadain
"""

import argparse
import logging
from pathlib import Path

from cli import add_common_args, setup_logging
from modules import NormFactor, SeqEntryReader, Writer

log = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser(
        description="Estimate average coverage statistics for each entry in a .so file.",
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
        "--end-distance",
        type=int,
        default=100,
        metavar="N",
        dest="enddist",
        help="Distance from sequence ends excluded when estimating coverage (default: 100).",
    )
    parser.add_argument(
        "--exclude-quantile",
        type=int,
        default=25,
        metavar="N",
        dest="quantile",
        help="Exclude the most extreme coverage quantiles (default: 25).",
    )
    parser.add_argument(
        "--outfile",
        "-o",
        type=Path,
        metavar="FILE",
        default=None,
        help="Output file; if omitted, output is written to stdout.",
    )
    add_common_args(parser)

    args = parser.parse_args()

    # no output file: data goes to stdout, so log only errors
    setup_logging(args, to_stdout=args.outfile is None)

    if not 0 <= args.quantile < 50:
        parser.error("--exclude-quantile must be between 0 and 49")
    if args.enddist < 0:
        parser.error("--end-distance must be >= 0")
    if not args.seqentry.is_file():
        parser.error(f"File not found: {args.seqentry}")

    with Writer(str(args.outfile) if args.outfile else None) as writer:
        for se in SeqEntryReader(str(args.seqentry)):
            cost = NormFactor.getCovStat(se, args.enddist, args.quantile)
            topr = [se.seqname, str(len(se.cov))]
            form = []
            for c in cost:
                if c is not None:
                    form.append(f"{c:.2f}")
                else:
                    form.append("na")
            topr.extend(form)
            writer.write("\t".join(topr))


if __name__ == "__main__":
    main()
