"""Run protocol and displacement checks against compiled contest programs."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SAMPLE = (ROOT / "examples/squares.in").read_text()


def run(binary, data):
    return subprocess.run([str(Path(binary).resolve())], input=data, text=True,
                          capture_output=True, timeout=10, check=True).stdout.splitlines()


def check(binary, distance):
    zero = "0.00000 0.00000"
    expected = ["OK", "9", *([zero] * 4), f"{distance} 0.00000",
                f"-{distance} 0.00000", f"0.00000 {distance}", zero,
                f"0.00000 -{distance}", "OK"]
    actual = run(binary, SAMPLE)
    if actual != expected:
        raise AssertionError((binary, expected, actual))
    print(f"{binary} passed 9 queries")


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit("Usage: python tests/check.py preliminary semifinal [semifinal-avx2]")
    check(sys.argv[1], "0.25000")
    check(sys.argv[2], "0.25001")
    if len(sys.argv) == 4:
        check(sys.argv[3], "0.25001")
        shifts = [f"{x/10:.1f} {y/10:.1f}" for x in range(-15, 16)
                  for y in range(-15, 16)]
        data = SAMPLE.split("OK")[0] + "OK\n961\n" + "\n".join(shifts) + "\nOK\n"
        scalar, simd = (run(path, data) for path in sys.argv[2:])
        if len(scalar) != 964 or scalar != simd:
            raise AssertionError("Scalar and SIMD results differ or are incomplete")
        print("Scalar and AVX2 agree on 961 grid queries")
