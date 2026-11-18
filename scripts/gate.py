import argparse

from hdprep import gate

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="config/config.yaml")
gate.main(parser.parse_args().config)
