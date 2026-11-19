import argparse

from hdscore import relax

parser = argparse.ArgumentParser(description="Comparison set: re-minimize every build after substitution")
parser.add_argument("--config", default="config/config.yaml")
parser.add_argument("--builds", nargs="*", help="only these build_ids")
parser.add_argument("--force", action="store_true", help="redo builds that are already minimized")
args = parser.parse_args()
relax.main(args.config, args.builds, args.force)
