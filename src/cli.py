"""Option handling shared by the subcommands that write an .so/.plotable stream."""

import logging

from version import __version__

LOG_FORMAT = "%(asctime)s - %(levelname)s - %(message)s"


def add_common_args(parser):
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


def setup_logging(args, to_stdout: bool):
    """Apply --log-level; when the data goes to stdout, log only errors so it stays clean."""
    logging.basicConfig(level=logging.INFO, format=LOG_FORMAT)
    logging.getLogger().setLevel("ERROR" if to_stdout else args.loglevel)
