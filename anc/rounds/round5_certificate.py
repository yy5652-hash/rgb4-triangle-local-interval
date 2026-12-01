"""Reproduce the one-binary-edge exclusion, using only Python stdlib and C++17."""
from fractions import Fraction as F
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
N = 100_000
# Each tuple bounds G,H from above even after allowing 3/100000 TV error.
# Endpoints of successive rows coincide. All entries are in units of 1/N.
INTERVALS = (
    (29375, 29400, 1851, 18866),
    (29400, 29450, 1847, 18821),
    (29450, 29500, 1839, 18732),
    (29500, 29700, 1832, 18642),
    (29700, 30000, 1802, 18285),
    (30000, 30420, 1757, 17757),
)


def root_data(lo, hi, g, h):
    r = F(lo, N)
    q = r*(1-r)
    if not (F(1, 9) < q and r <= F(hi, N) < F(1, 2)):
        raise ValueError("invalid monotonicity range")
    # Verify G+3/N <= g/N, H+3/N <= h/N at the left endpoint.
    for term, cap in ((q, g), (1-3*q, h)):
        diff = term - F(cap-3, N)
        if diff > 0 and diff*diff > 4*q**3:
            raise ValueError(f"cap too low on {lo}: {cap}")
    amin = (2*lo**2 - N*(h-N+3*hi+g))//(2*hi)
    if amin <= 0:
        raise ValueError("covariance did not force opposite branch shifts")
    pmin = N*amin//(N-lo+amin)
    return lo, hi, g, h, pmin, amin


# Integer LP slope proposals, rounded from a discovery run. Their origin and
# ordering have no bearing on acceptance in the verifier.
PLANES = """
0 0 50 0 -17  0 0 50 0 -16  0 0 50 0 -15  0 0 50 0 -14  0 0 50 0 -13  0 0 50 0 -12
0 0 50 0 -11  0 0 50 0 -10  0 0 50 0 -9  0 0 50 0 -8  0 17 33 0 -11  0 19 31 0 -12
0 20 30 0 -12  0 21 29 0 -12  0 22 28 0 -12  0 23 27 0 -12  0 24 26 0 -12  0 25 25 0 -12
1 24 25 0 -11  8 0 33 8 1  8 0 42 0 0  10 0 38 2 2  10 0 40 0 0  11 0 39 0 0
11 0 39 0 2  12 0 38 0 0  12 0 38 0 2  13 0 37 0 0  13 0 37 0 3  14 0 36 0 0
14 0 36 0 3  15 0 35 0 0  15 0 35 0 3  15 0 35 0 4  16 0 17 16 5  16 0 34 0 0
16 0 34 0 4  17 0 0 33 17  17 0 33 0 0  17 0 33 0 4  18 0 0 32 18  18 0 32 0 5
19 0 13 19 7  19 0 31 0 5  20 0 11 20 8  20 0 30 0 5  20 0 30 0 6  21 0 29 0 6
22 0 5 22 10  22 0 7 22 9  22 0 21 7 7  22 0 28 0 7  23 0 4 23 10  23 0 5 23 10
23 0 27 0 7  24 0 3 24 11  24 0 17 9 9  24 0 26 0 8  25 0 0 25 12  25 0 0 25 13
25 0 0 25 14  25 0 0 25 15  25 0 0 25 16  25 0 0 25 17  25 0 0 25 18  25 0 0 25 20
25 0 0 25 21  25 0 1 25 12  25 0 25 0 8  26 0 24 0 9  27 0 0 23 23  27 0 23 0 9
27 0 23 0 10  28 0 0 22 22  28 0 0 22 23  28 0 22 0 10  29 0 0 21 21  29 0 0 21 23
29 0 8 13 13  29 0 9 12 12  29 0 21 0 10  29 0 21 0 11  30 0 0 20 20  30 0 0 20 22
30 0 20 0 11  30 0 20 0 12  31 0 0 19 19  31 0 0 19 22  31 0 19 0 12  32 0 0 18 18
32 0 0 18 22  32 0 2 16 16  32 0 18 0 12  32 0 18 0 13  33 0 0 17 17  33 0 0 17 22
33 0 17 0 13  34 0 0 16 22  34 0 16 0 14  35 0 0 15 22  35 0 15 0 14  35 0 15 0 15
36 0 0 14 22  36 0 14 0 15  37 0 0 13 22  37 0 13 0 16  38 0 0 12 23  38 0 12 0 16
38 0 12 0 17  39 0 0 11 23  39 0 11 0 17  40 0 0 10 23  40 0 10 0 18  41 0 0 9 23
41 0 9 0 18  41 0 9 0 19  42 0 0 8 23  42 0 8 0 19  43 0 0 7 23  43 0 7 0 20
44 0 0 6 24  44 0 6 0 20  45 0 0 5 24  45 0 5 0 21  46 0 4 0 22  47 0 0 3 24
47 0 3 0 22  47 0 3 0 23  48 0 0 2 24  48 0 0 2 25  48 0 2 0 23  48 0 2 0 24
49 0 1 0 24  49 0 1 0 25  50 0 0 0 25  50 0 0 0 26  50 0 0 0 27  50 0 0 0 28
50 0 0 0 29  50 0 0 0 30  50 0 0 0 31  50 0 0 0 32  50 0 0 0 33  50 0 0 0 34
50 0 0 0 35  50 0 0 0 36  50 0 0 0 37  50 0 0 0 38  50 0 0 0 39  50 0 0 0 40
50 0 0 0 41  50 0 0 0 42
"""


def main():
    # Check all root bounds before starting the verifier.
    if INTERVALS[0][0] != 29375 or INTERVALS[-1][1] != 30420:
        raise ValueError("outer endpoints")
    if any(a[1] != b[0] for a, b in zip(INTERVALS, INTERVALS[1:])):
        raise ValueError("gap in cover")
    configs = [root_data(*cell) for cell in INTERVALS]
    with tempfile.TemporaryDirectory(dir=HERE) as directory:
        exe = str(Path(directory) / 'binary')
        subprocess.run(['clang++', '-O2', '-std=c++17', str(HERE/'round5_binary.cpp'),
                        '-o', exe], check=True, timeout=45)
        for config in configs:
            data = ' '.join(map(str, config)) + '\n' + PLANES
            result = subprocess.run([exe], input=data, text=True, capture_output=True,
                                    timeout=180)
            if result.returncode or not result.stdout.startswith('PASS '):
                raise RuntimeError(f'{config} {result.stderr.strip()}')
            print(config[:2], result.stdout.splitlines()[0], flush=True)


if __name__ == '__main__':
    main()
