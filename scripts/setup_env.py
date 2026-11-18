import argparse

from hdprep import environment

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="config/config.yaml")
environment.main(parser.parse_args().config)
