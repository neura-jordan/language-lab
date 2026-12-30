"""Check recorded results with Python 3.9+ using only the standard library."""
import csv
import gzip
import hashlib
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COLLATZ = ROOT / "collatz"
EQUATIONS = ROOT / "equations"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def manifest(folder):
    seen = set()
    for line in (folder / "MANIFEST.sha256").read_text().splitlines():
        digest, rel = line.split("  ", 1)
        path = (folder / rel).resolve()
        require(folder in path.parents and path not in seen, f"Invalid path {rel}")
        seen.add(path)
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        require(actual == digest, f"Changed file {rel}")
    require((folder / "LICENSE").read_bytes() == (ROOT / "LICENSE").read_bytes(),
            f"Different license in {folder.name}")
    require(len(seen) == (85 if folder == COLLATZ else 121), "Incomplete manifest")
    print(f"{folder.name} • {len(seen)} recorded file digests match")


def rows(file):
    with file.open(newline="", encoding="utf-8") as handle:
        yield from csv.DictReader(handle)


def orbit():
    witness = list(rows(COLLATZ / "review/witness.csv"))
    require(len(witness) == 228, "Witness length")
    x = start = int(witness[0]["state"])
    require(2 <= start < 2**154, "Witness out of range")
    for i, row in enumerate(witness):
        require((i, x, x % 8, int(x < start)) ==
                tuple(int(row[k]) for k in ("step", "state", "remainder_mod_8", "below_start")),
                f"Trajectory mismatch at step {i}")
        require((x < start or x % 8 == 7) == (i == 227), f"Event mismatch at {i}")
        x = (3 * x + 1) // 2 if x % 2 else x // 2
    require(int(witness[-1]["state"]) < start, "Expected a descent")
    bins = list(rows(COLLATZ / "review/bins.csv"))
    total = sum(int(b["count"]) for b in bins)
    require(len(bins) == 1062 and total == 1_820_181_220, "Histogram size or total")
    require(max(int(b["time"]) for b in bins) == 227, "Maximum event time")
    require(sum(int(b["count"]) for b in bins if int(b["time"]) == 227) == 1,
            "Number of starts attaining the bound")
    print(f"Collatz • first event at step 227, {total:,} records in the histogram")


def equations():
    methods = ("frozen", "blank", "solo", "permuted", "aligned")
    summaries = {(r["group"], r["method"]): r for r in rows(EQUATIONS / "Recovery.csv")
                 if r["trial"] == "blind"}
    data = gzip.decompress((EQUATIONS / "results/blind/outcomes.gz").read_bytes())
    require(len(data) == 10_000_000, "Unexpected number of decision records")
    # First count each mask, then sum over set bits. No third-party packages.
    exact = [[0] * 32 for _ in range(2)]
    rejected = [[0] * 32 for _ in range(2)]
    for i, (family, context, hit, changed, abstain) in enumerate(
            struct.iter_unpack("<5B5x", data)):
        require(family == i % 6 and context <= 1 and max(hit, changed, abstain) < 32,
                "Unexpected row layout or family")
        require(not (hit & abstain) and not (hit & ~1 and not context),
                "Inconsistent decision flags")
        group = int(family >= 3)
        exact[group][hit] += 1
        rejected[group][abstain] += 1
    def count(masks, bit):
        return sum(n for mask, n in enumerate(masks) if mask & (1 << bit))
    for bit, name in enumerate(methods):
        e = r = 0
        for i, group in enumerate(("practice families", "transfer families")):
            record = summaries[group, name]
            matches, rejects = count(exact[i], bit), count(rejected[i], bit)
            require((int(record["n"]), int(record["exact"]), int(record["abstained"])) ==
                    (sum(exact[i]), matches, rejects), f"Mismatch in {group} for {name}")
            e += matches
            r += rejects
        record = summaries["all", name]
        require((int(record["n"]), int(record["exact"]), int(record["abstained"]),
                 int(record["incorrect_returned"])) ==
                (1_000_000, e, r, 1_000_000-e-r), f"Total mismatch for {name}")
        print(f"{name:>10}  {e:>7,} exact   {r:>7,} abstained")
    require(exact[1][0] == 499_999 and exact[0][16] == 1, "Transfer or exclusive count")


if __name__ == "__main__":
    manifest(COLLATZ)
    manifest(EQUATIONS)
    orbit()
    equations()
    print("Checks passed. These checks do not repeat the searches or certify coverage.")
