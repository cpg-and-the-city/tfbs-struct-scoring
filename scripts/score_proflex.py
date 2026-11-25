import argparse
import logging

from hdscore import proflex

parser = argparse.ArgumentParser(description="ProFlex (FIRST) hydrogen-bond scores for every manifest build")
parser.add_argument("--config", default="config/config.yaml")
parser.add_argument("--builds", nargs="*", help="score only these build_ids")
parser.add_argument("--relaxed", action="store_true", help="score the per-build minimized comparison set")
parser.add_argument("--set", dest="coordinate_set", help="alternative structure set from config coordinate_sets")
args = parser.parse_args()
logging.basicConfig(level=logging.INFO, format="%(message)s")
proflex.main(args.config, args.builds, args.relaxed, args.coordinate_set)
