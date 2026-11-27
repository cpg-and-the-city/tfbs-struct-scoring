import argparse

from hdprep import qc

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="config/config.yaml")
qc.main(parser.parse_args().config)
