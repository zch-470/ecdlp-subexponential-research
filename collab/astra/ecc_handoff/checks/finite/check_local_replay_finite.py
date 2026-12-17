"""标准库核验局部重读的有限常数、单调重读段对以及小模型后验分解。"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from random import Random


def verify(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check_constants():
    # ln 2 = 2 atanh(1/3)，以几何级数控制尾项。
    x = F(1, 3)
    ln2_lo = 2 * (x + x**3 / 3)
    ln2_hi = ln2_lo + 2 * x**5 / (5 * (1 - x*x))
    inv_u = F(1, 2**126)
    verify(8 / (1 - 4*inv_u) < 12*ln2_lo, "distinct-block cost")
    verify(ln2_hi < F("0.7"), "ln 2 upper")
    verify((2**43 + 33) * inv_u < F(1, 2**82), "space budget")
    sq = 2**56 * F(7, 10) * 18 * 4 * 1536 / (3 * 2**82)
    verify(sq == F(63, 163840) < F("0.0197")**2, "information term")
    ignored = 4*inv_u + 16*inv_u + 1024*inv_u**2
    ignored += 2**12 * (F(1, 2**32) + inv_u**2)
    verify(ignored + F("0.0197") < F("0.02"), "rounding and bucket")
    g = lambda y: F("0.98") - (F(1, 34) + F(1, 256)) * y**2
    integral = F(4, 6) * (g(0) + 4*g(2) + g(4))
    verify(integral == F(16367, 5100), "integral")
    verify(integral - 4*inv_u > F("3.2"), "finite lower bound")
    print("finite integral", integral, "squared information term", sq)


def check_segment_pairs():
    count = 0
    for n in range(1, 10):
        for flags in product((False, True), repeat=n):
            selected = [i for i in range(n) if flags[i]]
            for suffix in (selected, selected[::-1]):
                schedule = list(range(n)) + suffix
                m = len(schedule)
                for segments in range(1, 11):
                    signatures = [set() for _ in range(n)]
                    for t, coordinate in enumerate(schedule):
                        signatures[coordinate].add(t * segments // m)
                    distinct = set(map(frozenset, signatures))
                    off_diagonal = sum(len(s) == 2 for s in distinct)
                    verify(off_diagonal <= segments, "monotone segment pairs")
                    verify(sum(map(len, distinct)) <= 3*segments, "pool cost")
                    count += 1
    print("monotone schedule and segment-count checks", count)


def check_posterior():
    # 五段共享坐标 3,4。两个已经对齐的类各保留一个同池坐标。
    # 当前三元类为 0,5,7，逐一改选源。仅检查二元独立输入的似然比。
    segments = [(0, 1, 2, 3), (3, 4), (4, 5, 6), (7, 8, 9), (10, 11)]
    current = (0, 5, 7)
    hidden = {0: (0, 2), 5: (5,), 7: (7, 9)}
    local = {0: (1, 3), 5: (4, 6), 7: (8,)}
    flip = {0: 0, 5: 1, 7: 0}
    select = lambda vec, inds: tuple(vec[i] for i in inds)
    checked = 0
    for seed in range(6):
        rng = Random(seed)
        tables = [dict((key, rng.randrange(2))
                       for key in product((0, 1), repeat=1+len(segment)))
                  for segment in segments]
        posterior = {i: Counter() for i in current}
        prior = []
        for vec in product((0, 1), repeat=12):
            tr = [0]
            for segment, table in zip(segments, tables):
                tr.append(table[(tr[-1],) + select(vec, segment)])
            tr = tuple(tr[1:])
            for i in current:
                posterior[i][tr, select(vec, local[i]), vec[i]] += 1
            if vec[1] == vec[10] and vec[8] != vec[6]:
                prior.append((tr, vec))
        for source in current:
            other = [i for i in current if i != source]
            exposed = sorted(set(range(12)) - set().union(*(hidden[i] for i in other)))
            base, post = Counter(), Counter()
            computed = {}
            for tr, vec in prior:
                z = tr, select(vec, exposed)
                base[z] += 1
                post[z] += int(vec[0] == vec[7] != vec[5])
                ratio = F(1)
                for i in other:
                    side = select(vec, local[i])
                    q = [posterior[i][tr, side, b] for b in (0, 1)]
                    value = vec[source] ^ flip[i] ^ flip[source]
                    ratio *= F(2*q[value], sum(q))
                verify(computed.setdefault(z, ratio) == ratio, "local measurability")
            for z, p in base.items():
                verify(computed[z] == F(4*post[z], p), "posterior factorization")
                checked += 1
    print("binary posterior ratios checked", checked)


if __name__ == "__main__":
    check_constants()
    check_segment_pairs()
    check_posterior()
