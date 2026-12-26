"""Check accelerometer voltage units and report the number of differing channel sets."""
import csv
from pathlib import Path


def channels(path):
    with path.open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    for row in rows:
        if row["name"].startswith(("Acl", "Acr")):
            assert row["units"] == "µV" and row["type"] == "MISC"
    return {row["name"] for row in rows}


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    pairs = list(root.glob("sub-*/ieeg/*dbsoff_channels.tsv"))
    assert pairs
    print("Pairs with differing channel sets:", sum(
        channels(off) != channels(off.with_name(off.name.replace("dbsoff", "dbson")))
        for off in pairs
    ))
