"""Check endpoint chords exactly, then run the complete integer cell cover."""
from fractions import Fraction as F
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
D = 10_000_000


def strict_upper(r, k, weight, t):
    q = r * (1 - r)
    linear = (k - weight) * 3 * r / 2 + weight * 3 * r**2
    a = 4 * k - 2 * weight
    return linear <= t or (linear - t)**2 < a**2 * q**3


def endpoint(r, k, weight):
    low, high = -D, 33 * D
    while high - low > 1:
        mid = (low + high) // 2
        if strict_upper(r, k, weight, F(mid, D)):
            high = mid
        else:
            low = mid
    if not strict_upper(r, k, weight, F(high, D)) or (r * D).denominator != 1:
        raise ValueError("invalid endpoint")
    return [str(int(r * D)), str(high)]


def arguments(lo, hi, k, weight):
    if not (0 < lo <= hi <= F(1, 2) and 8*lo*(1-lo) > 1 and 0 <= weight <= k):
        raise ValueError("convexity region")
    return [str(k), str(weight), *endpoint(lo, k, weight), *endpoint(hi, k, weight)]


def certify(exe, lo, hi, k, weight):
    args = arguments(lo, hi, k, weight)
    result = subprocess.run([str(exe), *args], check=True, capture_output=True,
                            text=True, timeout=1100)
    lines = result.stdout.splitlines()
    if len(lines) != 27 or not lines[-1].startswith("PASS 26 anchors "):
        raise RuntimeError("incomplete orbit cover")
    print(lo, hi, args, lines[-1], flush=True)


if __name__ == '__main__':
    with tempfile.TemporaryDirectory(dir=ROOT) as dest:
        exe = Path(dest) / 'verify'
        subprocess.run(['clang++', '-O3', '-std=c++17', str(ROOT/'round4_tilt.cpp'),
                        '-o', str(exe)], check=True, timeout=60)
        certify(exe, F(3042, 10000), F(305, 1000), 4, 1)
        certify(exe, F(305, 1000), F(31, 100), 8, 1)
        certify(exe, F(31, 100), F(43, 125), 1, 0)
