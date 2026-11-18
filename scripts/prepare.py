import argparse

from hdprep import prepare

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="config/config.yaml")
parser.add_argument("--force", action="store_true", help="redo templates that are already prepared")
args = parser.parse_args()
prepare.main(args.config, args.force)
