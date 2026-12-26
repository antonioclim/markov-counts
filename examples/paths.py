"""Show how a single table message decodes with two different return labels."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "software"))
from coding.run import build, decode, encode, observe


def main():
    encoder, decoder = build(5)
    outcomes = []
    for path in ("1121121", "1112121"):
        table, returns = observe(path)
        message = encode(table, encoder)
        label = sum(returns)
        if decode(label, message, decoder) != table:
            raise ValueError("the receiver failed to reconstruct the table")
        outcomes.append((table, message, label))
        print(f"{path}   label {label}   message {message}   decoded {table}")
    if outcomes[0][:2] != outcomes[1][:2] or [x[2] for x in outcomes] != [2, 4]:
        raise ValueError("unexpected path comparison")


if __name__ == "__main__":
    main()
