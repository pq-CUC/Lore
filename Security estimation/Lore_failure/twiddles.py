"""Directed integer enclosures for the roots used by the fixed-point spectral check."""
from pathlib import Path
import re
import math

H = 1 << 144
Q = 1 << 30

# Start from cos(pi/2)=0 and halve nine times to pi/1024.
lo = hi = 0
for _ in range(9):
    a, b = lo, hi
    lo = math.isqrt(H * (H + a) // 2)
    hi = math.isqrt(H * (H + b) // 2) + 1
sl = math.isqrt(H * (H - b) // 2)
sh = math.isqrt(H * (H - a) // 2) + 1


def mul(p, q):
    v = [x * y for x in p for y in q]
    return min(v) // H, -(-max(v) // H)


def add(p, q):
    return p[0] + q[0], p[1] + q[1]


def neg(p):
    return -p[1], -p[0]


def ok(x, z):
    return (x - 1) * H <= Q * z[0] <= Q * z[1] <= (x + 1) * H


root = Path(__file__).resolve().parents[2] / "Reference implementation"
for backend in ("SHAKE", "SM3"):
    text = (root / f"Lore-{backend}/ref/f_twiddles.h").read_text(encoding="utf-8")
    c, t = [
        list(map(int, re.findall(r"-?\d+", g)))
        for g in re.findall(r"f_(?:cos|sin)\[1024\]\s*=\s*\{([^}]+)\}", text)
    ]
    x, y = (H, H), (0, 0)
    for i in range(1024):
        assert ok(c[i], x) and ok(t[i], y)
        x, y = add(mul(x, (lo, hi)), neg(mul(y, (sl, sh)))), add(
            mul(x, (sl, sh)), mul(y, (lo, hi))
        )
    print(backend, "all 2048 table entries verified within 2^-30")
