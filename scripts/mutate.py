import argparse

from hdprep import variants

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="config/config.yaml")
variants.main(parser.parse_args().config)
