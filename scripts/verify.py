"""Reconstruct cubic Ising series from directional and projected coefficients."""
import csv
import json
from fractions import Fraction
from itertools import permutations
from math import comb, factorial
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def rows(name):
    with (DATA / name).open(encoding="utf-8", newline="") as stream:
        return [{k: int(v) for k, v in row.items()} for row in csv.DictReader(stream)]


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def weight(k, d):
    return (-1)**d * comb(2*k-1, d) if 0 <= d < 2*k else 0


def offset(k, i, j):
    return -weight(k, 2*k-1-i) if i == j else 0


def recover(projections):
    # The reflected half and every shifted term have smaller total degree.
    f = {}
    for k, i, j in sorted(projections, key=sum):
        def lower(a, b):
            return k*f[tuple(sorted((a, b, k)))] if min(a, b) > 0 else 0
        r = 2*k-1
        z = projections[k, i, j]-offset(k, i, j)
        z -= sum(weight(k, d)*lower(i-d, j-d) for d in range(1, r+1))
        z += sum(weight(k, d)*lower(r-j-d, r-i-d) for d in range(r+1))
        f[k, i, j] = z/k
        check(z.denominator == 1, (k, i, j))
    return f


def compare(f, main, end):
    for b in range(1, end+1):
        value = sum(b*len(set(permutations(t)))*x for t, x in f.items() if sum(t) == b)
        check(value == main[b], ("scalar", b, value))


def remainder(a, b):
    a = a[:]
    while len(a) >= len(b):
        c = a[-1]
        for j in range(1, len(b)+1):
            a[-j] -= c*b[-j]
        a.pop()
    return a


def rational(h):
    phi = {}
    for n in range(1, 10):
        p = [-1]+[0]*(n-1)+[1]
        for d, divisor in phi.items():
            if n % d:
                continue
            q = [0]*(len(p)-len(divisor)+1)
            for i in reversed(range(len(q))):
                q[i] = p.pop()
                for j, a in enumerate(divisor[:-1]):
                    p[i+j] -= q[i]*a
            check(not any(p), n)
            p = q
        phi[n] = p
    functions = json.loads((DATA/"rational_k8.json").read_text(encoding="utf-8"))
    check([p["k"] for p in functions] == list(range(1, 9)), "rational coverage")
    for p in functions:
        k, num, den = p["k"], p["numerator"], p["denominator"]
        check(den[0] == 1, k)
        expected = [1]
        for n, exponent in p["poles"].items():
            divisor = phi[int(n)]
            check(any(remainder(num, divisor)), ("cancelled pole", k, n))
            for _ in range(exponent):
                new = [0]*(len(expected)+len(divisor)-1)
                for i, a in enumerate(expected):
                    for j, x in enumerate(divisor):
                        new[i+j] += a*x
                expected = new
        check(den == [x*expected[0] for x in expected], ("denominator", k))
        check(max(map(int, p["poles"])) == k+1 and p["poles"][str(k+1)] == 1, k)
        if k <= 7:
            vals = [sum(h.get((k, i, m-i), 0) for i in range(m+1)) for m in range(23)]
            for m in range(23):
                check(sum(x*vals[m-i] for i, x in enumerate(den[:m+1]))
                      == (num[m] if m < len(num) else 0), ("rational", k, m))


def main():
    table = rows("zero_b32.csv")
    check([v["b"] for v in table] == list(range(1, 33)), "orders")
    a = {v["b"]: v["bA"] for v in table}
    for v in table:
        b = v["b"]
        check(v["energy"] == 4*a[b] and a[b] == sum(
            w["b"]*w["primitive"] for w in table if b % w["b"] == 0), ("Euler", b))
    print("Euler and energy identities through 32")
    oriented = rows("oriented_k7.csv")
    h = {(v["k"], v["i"], v["j"]): v["coefficient"] for v in oriented}
    check(len(h) == len(oriented), "duplicate directional row")
    rational(h)
    print("Eight rational denominators and directional sums through transverse degree 22 for k <= 7")
    full = {}
    for b in range(3, 24):
        for k in range(1, b//3+1):
            for i in range(k, (b-k)//2+1):
                j = b-k-i
                full[k, i, j] = Fraction(h.get((k, i, j), 0), k)
    compare(full, a, 23)
    print("Three-axis reconstruction through 23")
    active = {}
    records = rows("residues.csv")
    for v in records:
        k, i, j = v["k"], v["i"], v["j"]
        r = 2*k-1
        c = offset(k, i, j)
        check((v["constant"], v["scale"], v["m"], v["power_z"]) ==
              (c, factorial(k-1), i+j, i-j), v)
        pieces = ("series_parallel", "K4", "K4_vertex", "K4_edge", "wheel4", "K5_minus", "K5")
        check(sum(v[t] for t in pieces) == (v["R"]-c)*v["scale"], v)
        z = sum(weight(k, d)*(h.get((k, i-d, j-d), 0)
                              -h.get((k, r-j-d, r-i-d), 0)) for d in range(r+1))
        check(v["R"] == z+c, v)
        if k <= i:
            active[k, i, j] = Fraction(v["R"])
    check((len(records), len(active)) == (252, 147), "projection coverage")
    f = recover(active)
    check(all(full[t] == x for t, x in f.items()), "inversion")
    compare(f, a, 17)
    print("252 projections checked, 147 inverted, scalar coefficients through 17")


if __name__ == "__main__":
    main()
