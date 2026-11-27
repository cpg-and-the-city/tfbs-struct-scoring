import argparse
import logging

from hdmotif import build

parser = argparse.ArgumentParser(description="Per-position matrices and predicted motifs from the score tables")
parser.add_argument("--config", default="config/config.yaml")
parser.add_argument("--relaxed", action="store_true", help="use the per-build minimized comparison set")
parser.add_argument("--set", dest="coordinate_set", help="alternative structure set from config coordinate_sets")
args = parser.parse_args()
logging.basicConfig(level=logging.INFO, format="%(message)s")
build.main(args.config, args.relaxed, args.coordinate_set)
