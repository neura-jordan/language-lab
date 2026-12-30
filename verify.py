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
    require(len(seen) == {"collatz": 85, "equations": 121, "notes": 70}[folder.name], "Incomplete manifest")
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


def check_notes():
    papers = ROOT / "notes"
    cert = (papers / "independent/certificates.out").read_text().splitlines()
    counts = [tuple(map(int, line.split())) for line in cert]
    require(counts == [(n, (n-2)//3) for n in range(2,301)], "Root count table")
    challenge = list(rows(papers / "engine/challenge.csv"))
    paired = [r for r in challenge if r["substitute"]]
    result = (len(challenge), len(paired), sum(int(r["score"]) >= 2 for r in paired),
              sum(int(r["alternative_score"]) >= 2 for r in paired))
    require(result == (530,529,529,154), "Matched comparisons")
    audit = list(rows(papers / "collatz/full.csv"))
    require(len(audit) == 50 and audit[-1]["length"] == "TOTAL", "Group count")
    for key in ("prefixes","suffixes","words","same_bin","next_bin","count"):
        require(sum(int(r[key]) for r in audit[:-1]) == int(audit[-1][key]), "Audit column")
    require(all(int(r["prefixes"])*int(r["suffixes"]) == int(r["words"])
                and int(r["same_bin"])+int(r["next_bin"]) == int(r["count"])
                for r in audit[:-1]), "Group totals")
    require(int(audit[-1]["count"]) == 1_820_181_220, "Third enumeration")
    print("Parking • 299 lengths, 99 reversals at 300 seats, matched counts 529 and 154")
    print("First-event filter • 49 groups, 1,820,181,220 starts")


if __name__ == "__main__":
    manifest(ROOT / "notes")
    check_notes()
    manifest(COLLATZ)
    manifest(EQUATIONS)
    orbit()
    equations()
    print("Checks passed. These checks do not repeat the searches or certify coverage.")
