import argparse

from hdprep import contacts

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="config/config.yaml")
contacts.main(parser.parse_args().config)
