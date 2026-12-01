import argparse

from hdprep import decoys

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="config/config.yaml")
decoys.main(parser.parse_args().config)
