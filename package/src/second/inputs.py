"""Check that both programs use the same two coefficient tables."""
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rows(path):
    return [tuple(map(float.fromhex, r.split(","))) for r in re.findall(r"^\{(.*)\},?$", path.read_text(), re.M)]


for own, other, count in (("nodes.inc", "../crisis/spline.h", 353), ("range/nodes.inc", "../range/shape.h", 99)):
    a, b = rows(HERE / own), rows(HERE / other)
    if len(a) != count or a != b:
        raise SystemExit("coefficient tables differ: " + own)
print("tables agree")
