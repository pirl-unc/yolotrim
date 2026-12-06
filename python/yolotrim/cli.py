import argparse

from .yolotrim import trim_fastq

parser = argparse.ArgumentParser(
    "yolotrim",
    description="Heuristic adapter and poly-A trimmer for Iso-Seq reads",
)
parser.add_argument("--input", help="Input FASTQ file", required=True)
parser.add_argument("--output", help="Output FASTQ file", required=True)


def main() -> None:
    print("=== yolotrim ===")
    args = parser.parse_args()
    print(f"Args: {args}")
    trim_fastq(args.input, args.output)
