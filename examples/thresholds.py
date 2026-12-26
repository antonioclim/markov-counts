"""Read the triple-design sensitivity comparison without solving a new problem."""
from fractions import Fraction
import json
from pathlib import Path


def main():
    source = Path(__file__).resolve().parents[1] / "results" / "certificates.json"
    cases = json.loads(source.read_text("utf-8"))["triples"]["experiments"]
    for row in cases:
        choices = row["pool"]
        baseline = row["finite_rule"]["threshold"]
        alternative = row["repeat_exclusion_only"]
        fraction = Fraction(alternative["infinite"], choices**3)
        threshold = alternative["threshold"]
        if (fraction > Fraction(1, 4)) != (threshold is None):
            raise ValueError("unexpected threshold status in the stored experiments")
        print(choices, row["ratio"], fraction, baseline, threshold or "no finite threshold")


if __name__ == "__main__":
    main()
