"""F17 有限常数与二元消息模型中两个条件似然比的独立核验。

只使用 Python 标准库和整数、有理数。小模型枚举检验条件化和改写，
不对真实群或编码做计算，也不以枚举代替一般命题的证明。
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def constants():
    j = 2**14
    inv_u = F(1, 2**126)
    # ln 2 = 2 atanh(1/3)，头两项及其余几何上界。
    x = F(1, 3)
    lo = 2 * (x + x**3 / 3)
    hi = lo + 2 * x**5 / (5 * (1 - x*x))
    require(8 / (1 - 4*inv_u) < 12*lo, "distinct-block factor")
    require(hi/2 < F(7, 20), "Pinsker constant")
    require((2**43 + 33)*inv_u < F(1, 2**82), "message length")
    # 8 sqrt(480) + (sqrt(14) + sqrt(2)) sqrt(7) < 193.
    require(22**2 > 480 and 4**2 > 14 and F(3, 2)**2 > 2 and 3**2 > 7,
            "radical majorants")
    require(8 * 22 + (4 + F(3, 2))*3 < 193, "sum of radical majorants")
    small = 4*inv_u + 2**12*(F(1, 2**32) + inv_u**2)
    sq = (2**12 * 193)**2 * j * F(7, 20) * 4 * F(1, 2**82)
    require(small < F("0.0001") and sq < (F("0.0001") - small)**2,
            "F17b finite error")
    tail = lambda y: 1 - F("0.0001") - (F(1, 16) + F(1, 2*j))*y**2
    # Simpson 对二次式给出精确积分，包含末端可能为负的一小段。
    coefficient = F(4, 6)*(tail(0) + 4*tail(2) + tail(4))
    require(coefficient == F("2.665615625"), "tail integral")
    require(coefficient - 4*inv_u > F("2.665"), "F17")
    print("F17 finite integral", coefficient, "and endpoint loss verified")


# 形式 0,1 各出现两次，组成占四对的相遇类。形式 2 与单次 3 占两对。
# 单次 4 与 5 占一对。在第 1 段改写 3 时，4 是 K'，已改写的第 3 段要用它。
# 6,7 是两个纯色池中的非活跃重复坐标，8 跨两色。9,10 是单次干扰坐标。
SEGMENTS = ((0, 2, 6), (1, 3, 4, 7, 9), (0, 2, 6, 8), (1, 5, 7, 8, 10))
SCOPE = tuple(range(11))
VISITS = {i: {s for s, seg in enumerate(SEGMENTS) if i in seg} for i in SCOPE}


def pick(v, ids):
    return tuple(v[i] for i in ids)


def make_machine(seed):
    rng = Random(seed)
    tables = []
    for seg in SEGMENTS:
        tab = {}
        for m in (0, 1):
            for bits in product((0, 1), repeat=len(seg)):
                # 0,1 是未停状态。2,3 是首次停止时的二元桶号。
                tab[m, bits] = rng.choice((0, 0, 0, 1, 1, 1, 2, 3))
        tables.append(tab)

    def transcript(v):
        out = []
        state = 0
        for tab, seg in zip(tables, SEGMENTS):
            # 此前停止后只留下统一的吸收消息，不在随后各段重复桶号。
            state = 4 if state >= 2 else tab[state, pick(v, seg)]
            out.append(state)
        return tuple(out)

    return transcript


def valid_colorings():
    for n in (4, 5):
        count = sum(c[0] == c[1] and c[2] != c[0] and len(set(c[2:])) == 1
                    for c in product((0, 1), repeat=n))
        require(F(count, 2**n) >= F(1, 16), "two-color retention")
    for colors in product((0, 1), repeat=len(SEGMENTS)):
        pools = [{i for i, visits in VISITS.items()
                  if len(visits) > 1 and {colors[j] for j in visits} == {c}}
                 for c in (0, 1)]
        if any(0 in pools[c] and 1 in pools[1-c] for c in (0, 1)):
            yield pools


def check_two_colors(rows):
    checks = 0
    for pools in valid_colorings():
        outside = set(SCOPE) - pools[0] - pools[1]
        for a, b in ((0, 1), (1, 0)):
            hidden = next(pool for pool in pools if b in pool)
            visible = next(pool for pool in pools if a in pool)
            k = hidden & {2}
            y = sorted(outside | k)
            retained = sorted(visible | outside | k)
            local, base, planted = Counter(), Counter(), Counter()
            for v, tr in rows:
                local[tr, pick(v, y), v[b]] += 1
                z = tr, pick(v, retained)
                base[z] += 1
                planted[z] += int(v[b] == 1 - v[a])
            for (tr, vals), n in base.items():
                vector = dict(zip(retained, vals))
                counts = [local[tr, pick(vector, y), bit] for bit in (0, 1)]
                density = F(2 * counts[1-vector[a]], sum(counts))
                require(density == F(2 * planted[tr, vals], n), "two-pool ratio")
                checks += 1
    return checks


def check_reverse(rows, run):
    checks = 0
    for seg, changed, source, keep in ((3, 5, 4, ()), (1, 3, 2, (4,))):
        singles = {i for i in SEGMENTS[seg] if len(VISITS[i]) == 1}
        repeats = sorted(set(SEGMENTS[seg]) - singles)
        exterior = sorted((set(SCOPE) - singles) | set(keep))
        posterior = Counter()
        for v, tr in rows:
            side = (tr[seg-1], tr[seg], pick(v, repeats), pick(v, keep))
            posterior[side, v[changed]] += 1
        before, after = Counter(), Counter()
        expected, outputs = {}, {}
        by_visible = {}
        for v, tr in rows:
            if v[1] == v[0]:
                continue  # mu 下两个重复成员的值恰好互补。
            old = list(v)
            if seg == 1:
                old[5] = 1-old[4]  # 后段先前已经改写。
            new = old[:]
            new[changed] = 1-new[source]
            entry = pick(v, exterior)
            for vec, dist in ((old, before), (new, after)):
                full = run(vec)
                require(full[:seg] == tr[:seg], "entrance unaffected")
                key = (entry, full[seg])
                dist[key] += 1
                bucket = next((x for x in full if x in (2, 3)), -1)
                require(outputs.setdefault(key, bucket) == bucket, "suffix reconstruction")
            side = (tr[seg-1], tr[seg], pick(v, repeats), pick(v, keep))
            mass = [posterior[side, bit] for bit in (0, 1)]
            density = F(2*mass[1-v[source]], sum(mass))
            key = (entry, tr[seg])
            require(expected.setdefault(key, density) == density, "old exit measurability")
            projected = (tr, pick(v, repeats), pick(v, (2, 3, 4, 5, 9, 10)))
            require(by_visible.setdefault(projected, density) == density,
                    "density on repeated-pair observation")
        require(set(after) <= set(before), "conditional support")
        for key, n in before.items():
            require(F(after[key], n) == expected[key], "reverse alignment ratio")
            checks += 1
        for b in (2, 3):
            net = sum(after[key] - before[key] for key in before if outputs[key] == b)
            deficit = sum(max(0, before[key] - after[key]) for key in before)
            require(abs(net) <= deficit, "bucket change bounded by exit TV")
    return checks


def main():
    constants()
    two = reverse = 0
    for seed in range(6):
        run = make_machine(seed)
        rows = [(v, run(v)) for v in product((0, 1), repeat=len(SCOPE))]
        two += check_two_colors(rows)
        reverse += check_reverse(rows, run)
    print("two-color posterior ratios", two)
    print("reverse conditional exit ratios", reverse)


if __name__ == "__main__":
    main()
