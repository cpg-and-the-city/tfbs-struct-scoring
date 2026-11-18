import argparse

from hdprep import fetch

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="config/config.yaml")
fetch.main(parser.parse_args().config)
