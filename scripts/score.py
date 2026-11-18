import argparse
import logging

from hdscore import score

parser = argparse.ArgumentParser(description="Hydrogen-bond scores for every build in the manifest")
parser.add_argument("--config", default="config/config.yaml")
parser.add_argument("--builds", nargs="*", help="score only these build_ids")
args = parser.parse_args()
logging.basicConfig(level=logging.INFO, format="%(message)s")
score.main(args.config, args.builds)
