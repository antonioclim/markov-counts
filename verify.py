"""Check the distribution and cross-check the exact finite results.

The default mode checks the file inventory, digests and selected numerical
identities. Use --replay to repeat the computations, test the example and
run the negative controls. Python 3.10 or later is required.
"""

import argparse
import ast
from itertools import product
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import stat
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PROGRAMS = ("comparison", "certificate", "independent", "records", "structure", "encoding")
MANIFEST = "SHA256SUMS.txt"
PAYLOAD = {
    ".gitattributes", "CITATION.cff", "CITATION.md", "README.md", "RIGHTS.md",
    "RELEASE_NOTES.md", "VERSION", "LICENSES/MIT.txt", "LICENSES/CC-BY-4.0.txt",
    "docs/experiments.md", "docs/results.md", "examples/lag_two.py",
    "tests/independent_check.py", "verify.py",
} | {f"src/{name}.py" for name in PROGRAMS} | {f"results/{name}.json" for name in PROGRAMS}


def require(ok, label):
    if not ok:
        raise ValueError(label)


def inventory():
    """Check the exact tree before opening any payload or reading the manifest."""
    expected = PAYLOAD | {MANIFEST}
    directories = {Path(p).parent.as_posix() for p in PAYLOAD} - {"."}
    found = set()

    def visit(folder):
        for item in folder.iterdir():
            path = item.relative_to(ROOT).as_posix()
            info = item.lstat()
            # Reject symbolic links and Windows junctions before descending.
            require(not stat.S_ISLNK(info.st_mode) and not
                    (getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT),
                    "Linked path " + path)
            if path == ".git":
                require(stat.S_ISDIR(info.st_mode) or stat.S_ISREG(info.st_mode),
                        "Unsupported .git entry")
                continue
            if stat.S_ISDIR(info.st_mode):
                require(path in directories, "Unexpected directory " + path)
                visit(item)
            else:
                require(path in expected and stat.S_ISREG(info.st_mode), "Unexpected file " + path)
                found.add(path)

    visit(ROOT)
    require(found == expected, "Missing files " + ", ".join(sorted(expected - found)))

    # Reconstruct the entire manifest from the fixed inventory. No path read
    # from the manifest is ever passed to the file system.
    records = [sha256((ROOT / path).read_bytes()).hexdigest() + "  " + path + "\n"
               for path in sorted(PAYLOAD)]
    require((ROOT / MANIFEST).read_bytes() == "".join(records).encode("utf-8"),
            "Manifest mismatch")
    print("Verified", len(records), "files.", flush=True)


def distinct_keys(pairs):
    require(len(pairs) == len(dict(pairs)), "Duplicate JSON key")
    return dict(pairs)


def compare_codes(c):
    """Read the three tables of literal assignments and reconstruct the decoder."""
    # Independent reading of the colour classes by message, in order.
    groups = {
        "table_fixed": ("2122 1111", "1112 2222", "1121", "1222", "1221"),
        "I": ("1222 1111", "2122", "1112 1221", "1121 2222"),
        "II": ("1222 1111", "2122", "1121 1221", "1112 2222"),
        "path": ("111 221", "112 222", "211 212", "121 122"),
        "constant_or_w3": ("1111", "1112", "1121", "1221", "1222", "2122", "2222"),
    }
    codes = c["assignments"]
    require(set(codes) == set(groups), "Code names")
    sizes = {}
    for name, columns in groups.items():
        expected = {b: i for i, col in enumerate(columns, 1) for b in col.split()}
        used = codes[name]
        require(used == expected and all(type(v) is int for v in used.values()), name)
        field = "table_shared" if name in ("I", "II") else name
        size = len(set(used.values()))
        require(size == len(columns) == sizes.setdefault(field, size), "Alphabet size")
    require(c["alphabet"] == sizes and all(type(v) is int for v in c["alphabet"].values()),
            "Alphabet report")

    # Read the literal assignments without importing or executing the source.
    tree = ast.parse((ROOT / "src" / "certificate.py").read_text(encoding="utf-8"))
    fn, = (f for f in tree.body if isinstance(f, ast.FunctionDef) and f.name == "codes")
    literals = {s.targets[0].id: s.value for s in fn.body if isinstance(s, ast.Assign)
                and isinstance(s.targets[0], ast.Name)}
    tables, colours = map(ast.literal_eval, literals["five"].args[0].args)
    laws = ast.literal_eval(literals["laws"])
    require(len(set(tables)) == len(tables) == 7 and set(laws) == {"I", "II"},
            "Literal assignments")
    for name, values in {"table_fixed": colours, **laws}.items():
        require(len(values) == 7 and all(type(v) is int for v in values)
                and dict(zip(tables, values)) == codes[name], "Source colours " + name)

    # Reconstruct each decoding cell from its set of possible targets.
    require(c["required_words"] == 24 and c["lost_words"] == {"I": "1121", "II": "2111"},
            "Required words")
    weights = {"1": 141, "2": 120, "3": 1880}
    for name, code in codes.items():
        cells = {}
        for chars in product("123", repeat=4):
            w = "".join(chars)
            b = "".join(sorted((w[:2], w[1:3])))
            h = sum(weights[x] for x, y in zip(w[:2], w[2:]) if x == y)
            if name == "constant_or_w3":
                h = 0
            key = w[:3] if name == "path" else b
            if "3" in w[:3]:
                require(key not in code, "Default rule")
                continue
            cells.setdefault((h, code[key]), {}).setdefault(b, []).append(w)
        collisions = {k: v for k, v in cells.items() if len(v) > 1}
        if name in ("I", "II"):
            require(set(collisions) == {(141, 3)} and "1221" in collisions[141, 3],
                    "Shared collision")
            lost = [w for b, paths in collisions[141, 3].items() if b != "1221" for w in paths]
            require(lost == [c["lost_words"][name]], "Shared loss")
        else:
            require(not collisions, "Unexpected collision")


def compare():
    """Check common denominators, losses, image sizes and incidence counts."""
    p, c, i, r, s, q = (json.loads((ROOT / "results" / (k + ".json")).read_bytes(),
                                    object_pairs_hook=distinct_keys) for k in PROGRAMS)
    compare_codes(c)
    v = p["price"]
    require(v["denominator"] == c["independent"]["denominator"] == 90**4, "J denominator")
    require(v["best_success"]["weighted_3"] == c["independent"]["three_weighted"], "list 3")
    require(v["best_success"]["w3_6"] == c["independent"]["six_w3"], "list 6")
    first, last = map(Fraction, v["joint_range"])
    require(first == Fraction(c["rare_bound"]) < Fraction(1, 10) < last ==
            1 - Fraction(v["attainment"], 90**4), "order effect")
    f = c["fixed"]
    d = f["denominator"]
    losses = f["omissions"]
    require(losses == i["omissions"] and d == i["denominator"] == 90 * 5640**3,
            "omission matrix")
    require(len(losses) == 10 and all(set(row) == set("0AB") for row in losses.values()),
            "omission coverage")
    for k, row in losses.items():
        require(f["maxima"][k] == [max(row, key=row.get), max(row.values())], k)
    fixed = min(max(z.values()) for z in losses.values())
    weak = max(min(z[x] for z in losses.values()) for x in "0AB")
    require(fixed == i["example"]["error"] == 2387667432310 and
            weak == i["changing_omission"] == 1997240747013, "order of decisions")
    require(Fraction(weak, d) < Fraction(c["target"]) == Fraction(59, 400) <
            Fraction(fixed, d) == Fraction(f["lower"]), "fixed rule")
    require(last < Fraction(c["shared_upper"]) == Fraction(i["shared"]) <
            Fraction(c["target"]), "shared rule")
    images = r["observations"]["image_sizes"]
    require(len(images) == 47 and images["2"] == [10, 10, 10] and
            images["47"] == [17501, 17571, 17572], "label counts")
    require(sum(t["contexts"] for t in s["contexts"].values()) == 962 and
            s["bands"]["wrong_sign"] == 40989, "lattice and shifts")
    require(q["mixed_radix"] == 9837 and q["dictionary"]["graphs"] == 19607 and
            q["dictionary"]["distinct_labeled_graphs"] == 647 and
            q["dictionary"]["unique_decodings"] == 162468,
            "encoding checks")
    print("Cross-checks passed.")


def normalise_output(raw):
    """Only platform newlines in captured stdout may differ from stored bytes."""
    return raw.replace(b"\r\n", b"\n")


def replay():
    """Run each calculation in fresh isolated interpreters with and without -O."""
    require(normalise_output(b"A\r\nB\nC\rD\\r\\n") == b"A\nB\nC\rD\\r\\n",
            "Output line endings")
    for k in PROGRAMS:
        ref = (ROOT / "results" / (k + ".json")).read_bytes()
        for flags in ("-IBS", "-OIBS"):
            script = ROOT / "src" / (k + ".py")
            got = subprocess.check_output([sys.executable, flags, str(script)])
            require(normalise_output(got) == ref, k + " output")
            print(k, flags, "matched.", flush=True)

    illustration = json.loads((ROOT / "results/comparison.json").read_bytes(),
                              object_pairs_hook=distinct_keys)["illustration"]
    expected = [dict(path=w, **illustration[w]) for w in ("1121121", "1112121")]
    for flags in ("-IBS", "-OIBS"):
        example = ROOT / "examples/lag_two.py"
        got = subprocess.check_output([sys.executable, flags, str(example)])
        require(json.loads(got, object_pairs_hook=distinct_keys) == expected, "Path example")
        print("lag_two", flags, "matched.", flush=True)
        test = ROOT / "tests/independent_check.py"
        subprocess.run([sys.executable, flags, str(test)], check=True)


def negatives():
    """Alter one expression in memory and require the specific intended failure.

    The modified program is supplied on standard input to a fresh interpreter
    with optimisation enabled. The source files are never overwritten.
    """
    tests = (
        ("comparison", "1121121", "1121122", "figure counts"),
        ("comparison", "4398229, 32805000", "4398230, 32805000", "price interval"),
        ("certificate", "1880, 3619, 141", "1880, 3618, 142", "stationarity"),
        ("certificate", "if sizes[h] > 1", "if sizes[h] >= 1", "incidences"),
        ("certificate", "D - success(row, 4, (h, b))", "D - success(row, 4)", "fixed omission"),
        ("certificate", "(2, 4, 3, 1, 3, 4, 1)", "(2, 4, 3, 1, 4, 4, 1)", "decoder collision"),
        ("certificate", "lam = F(47, 87)", "lam = F(46, 87)", "mixture weights"),
        ("independent", "- K*t", "- (K+1)*t", "list tail"),
        ("independent", "b['1231'] == fifth", "b['1331'] == fifth", "replacement"),
        ("independent", "weak = max(min(z[x]", "weak = max(max(z[x]", "quantifiers"),
        ("records", "if k == i else 0", "if i == j else 0", "two transitions"),
        ("records", "return labels[w]//2", "return labels[w]//200", "grid A"),
        ("records", "second = (47, -40, 0)", "second = (46, -40, 0)", "orthogonality"),
        ("records", "-17*141+20*120", "-17*141+21*120", "lift two"),
        ("records", "(y-z, t-x)", "(y+z, t-x)", "symmetric part"),
        ("structure", "f(j, 0, i)", "f(j, 0, j)", "last contrast"),
        ("structure", "c[0]-h[0]", "c[0]+h[0]", "translation"),
        ("structure", "a+2*tau)", "a+tau)", "half-open grids"),
        ("encoding", "m*(m+2*eta)", "m*(m+eta)", "ratio identity"),
        ("encoding", "index.get(y, [])", "[]", "different colour"),
        ("certificate", "(2, 3, 4, 1, 3, 4, 1)", "(2, 3, 4, 1, 3, 4, 5)", "symbol range"),
        ("certificate", "(2, 4, 3, 1, 3, 4, 1)", "(2, 4, 3, 1, 3, 4, 5)", "symbol range"),
        ("certificate", "(1, 2, 3, 4, 5, 2, 1)", "(1, 2, 3, 4, 6, 2, 1)", "symbol range"),
        ("certificate", "(1, 2, 3, 4, 5, 2, 1)", "(1, 2, 3, 4, 0, 2, 1)", "symbol range"),
        ("certificate", "(2, 3, 4, 1, 3, 4, 1)", "(2, 3, 4, 1, 3, 4, True)", "symbol range"),
        ("certificate", "(2, 4, 3, 1, 3, 4, 1)", "(2, 4, 3, 1, 3, 4, 1.0)", "symbol range"),
        ("certificate", "(2, 3, 4, 1, 3, 4, 1)", "(2, 3, 4, 1, 3, 4)", "rule length"),
        ("certificate", "(2, 4, 3, 1, 3, 4, 1)", "(2, 4, 3, 1, 3, 4, 1, 1)", "rule length"),
        ("certificate", "(4 if w[0] == 0 else 3)", "(5 if w[0] == 0 else 3)", "symbol range"),
        ("certificate", "assignment.get(key(w), 1)", "assignment.get(key(w), 2)", "default message"),
        ("certificate", "b: i for i, b", "b: min(6, i) for i, b", "alphabet coverage"),
        ("encoding", "graphs.add((P, edges))", "graphs.add(edges)", "graph counts"),
    )
    require(len(tests) == len(set(tests)) == 32, "Negative controls")
    for number, (k, old, new, why) in enumerate(tests, 1):
        code = (ROOT / "src" / (k + ".py")).read_text(encoding="utf-8")
        require(code.count(old) == 1 and old != new, k + " substitution")
        r = subprocess.run([sys.executable, "-OIBS", "-"],
                           input=code.replace(old, new).encode(), capture_output=True)
        require(r.returncode != 0 and
                r.stderr.decode(errors="replace").strip().endswith("ArithmeticError: " + why),
                "Expected rejection for " + why)
        print("Rejected", number, k, why, flush=True)
    print("Negative controls passed", len(tests))


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--replay", action="store_true",
                      help="Repeat all calculations in both modes and run 32 negative controls.")
    run = args.parse_args()
    inventory()
    compare()
    if run.replay:
        replay()
        negatives()
        inventory()
    print("PASS")
