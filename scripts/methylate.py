import argparse

from hdprep import methylate

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="config/config.yaml")
methylate.main(parser.parse_args().config)
