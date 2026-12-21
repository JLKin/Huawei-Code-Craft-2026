"""Compare displacement quality on two complementary right triangles."""
import argparse
import math
from decimal import Decimal

from check import run

UNIT = 100_000  # integer units of the five-decimal output format
GRID = [(i * 1000, j * 1000) for i in range(-100, 101) for j in range(-100, 101)]
HEADER = "3 3\n0 0 1 0 0 1\n1 1 0 1 1 0\nOK\n"
DATA = HEADER + f"{len(GRID)}\n" + "".join(
    f"{x/UNIT:.5f} {y/UNIT:.5f}\n" for x, y in GRID
) + "OK\n"


def overlap(x, y):
    # A - B = 2A - (1,1). Its open interior means positive overlap area.
    return x > -UNIT and y > -UNIT and x + y < 0


def ticks(token):
    value = Decimal(token) * UNIT
    if not value.is_finite() or value != int(value):
        raise ValueError(f"Invalid displacement: {token}")
    return int(value)


def compare(binary):
    lines = run(binary, DATA)
    if (len(lines) != len(GRID) + 3 or lines[:2] != ["OK", str(len(GRID))]
            or lines[-1] != "OK"):
        raise ValueError(f"{binary}: check framing and missing newlines")
    extra = residual = 0
    travel = 0.0
    for (x, y), line in zip(GRID, lines[2:-1]):
        u, v = map(ticks, line.split())
        extra += not overlap(x, y) and (u, v) != (0, 0)
        residual += overlap(x + u, y + v)
        travel += math.hypot(u, v) / UNIT
        if (x, y) in [(0, 0), (-20000, -20000)]:
            print(f"  ({x/UNIT:g}, {y/UNIT:g}) -> {line}")
    print(f"  unnecessary moves={extra}, remaining overlaps={residual}, "
          f"mean distance={travel/len(GRID):.6f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", nargs="+")
    args = parser.parse_args()
    count = sum(overlap(x, y) for x, y in GRID)
    print(f"{len(GRID)} queries, {count} overlapping, {len(GRID)-count} clear or touching")
    for path in args.binaries:
        print(path)
        compare(path)
