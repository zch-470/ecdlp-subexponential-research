"""不交池幂次下界的有限常数与条件分布核验，只使用标准库。

固定其余不活跃池，在余下六个符号上枚举 3 个池，每池两个坐标。
第 1、2 池共享一个指定坐标值，第 2、3 池共享另一个。覆盖同池
有两个选中坐标、每池多次发送消息、以及仅单池放宽抽样三种细节。
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random


def require(check, why):
    if not check:
        raise ArithmeticError(why)


def constants():
    # u >= 2^32。以下用 u^(1/3) >= 2^10 的弱有理界。
    c = F("1.001")
    require(F(1, 2**32) < F(".001"), "ceiling")
    require(65*c*c / (9*2**20) < F(".001"), "J/m")
    require(c / (3*2**25) + F(1, 2**64) < F(".001"), "m/R and exceptions")
    require(F(3, 64) < 1, "entropy correction")
    # ln 2 = 2 atanh(1/3)；第二项起分母不小于 3。
    x = F(1, 3)
    require(2*x + 2*x**3/(3*(1-x*x)) < F("0.7"), "Pinsker constant")
    squared = F(".35")*66*c**6 / 3**6
    require(squared < F(".179")**2, "square root")
    total = F(".001") + F(1, 16) + F(1, 128) + F("3.003")/64 + F(".179")
    require(total < F(".30"), "success upper bound")
    require(F(".7")*(F(1, 3) - F(2, 2**32)) > F(1, 5), "mean lower bound")
    # Explicit d=2, one TiB case with u >= 2^127.
    s = 2**43
    require(2*(s+5)*3**6 < 2**127, "state threshold")
    require(2**(7*127) > (5*2**138)**6*2*(s+5), "two-pass order example")
    print("rational upper bound", total, "mean coefficient > 1/5, two-pass example > 2^138")


POOLS = ((0, 1), (2, 3), (4, 5))
SELECTED = ((0,), (2, 3), (4,))
SYMBOLS = range(6)
ORDER = (0, 1, 2, 2, 1, 0)


def pick(vec, inds):
    return tuple(vec[i] for i in inds)


def posterior_test(seed):
    rng = Random(seed)
    tables = [
        {key: rng.randrange(2) for key in product(range(2), SYMBOLS, SYMBOLS)}
        for _ in ORDER
    ]

    def messages(v):
        tr = [0]
        for p, table in zip(ORDER, tables):
            a, b = POOLS[p]
            tr.append(table[tr[-1], v[a], v[b]])
        return tuple(tr[1:])

    q0, qx = Counter(), Counter()
    selected_mass = [defaultdict(Counter) for _ in POOLS]
    mixed = [defaultdict(Counter) for _ in POOLS]
    baseline = [defaultdict(Counter) for _ in POOLS]
    others = [sorted(set(SYMBOLS) - set(pool)) for pool in POOLS]
    for v in product(SYMBOLS, repeat=6):
        tr = messages(v)
        q0[tr] += 1
        if v[0] == v[2] and v[3] == v[4]:
            qx[tr] += 1
        for p in range(3):
            sample = pick(v, SELECTED[p])
            selected_mass[p][tr][sample] += 1
            rest = pick(v, others[p])
            if len(set(rest)) == len(rest):
                mixed[p][tr, rest][sample] += 1
            if len(set(v)) == len(v):
                baseline[p][tr, rest][sample] += 1

    # Qx 的消息似然比，用两个独立均匀源符号对后验乘积求平均。
    require(sum(q0.values()) == 6**6 and sum(qx.values()) == 6**4, "sample counts")
    for tr, total in q0.items():
        value = F(0)
        for a, b in product(SYMBOLS, repeat=2):
            row = ((a,), (a, b), (b,))
            ratio = F(1)
            for p, sample in enumerate(row):
                ratio *= F(6**len(sample)*selected_mass[p][tr][sample], total)
            value += ratio / 36
        require(value == F(qx[tr]*36, total), "simultaneous source ratio")

    conditional = 0
    for p in range(3):
        for (tr, rest), counts in mixed[p].items():
            denom = sum(counts.values())
            for sample, weight in counts.items():
                require(weight*q0[tr] == denom*selected_mass[p][tr][sample],
                        "single-pool posterior equality")
            conditional += 1

        # 在真实无放回基准下比较两个后验。联合与边缘各付一次 TV。
        weighted = F(0)
        for key, counts in baseline[p].items():
            base = sum(counts.values())
            mix_counts = mixed[p][key]
            mix = sum(mix_counts.values())
            distance = sum(abs(F(counts[val], base) - F(mix_counts[val], mix))
                           for val in set(counts) | set(mix_counts)) / 2
            weighted += base*distance/720
        # 给定四个不同的外部值，两个池内值要从剩余二个符号无放回取。
        exact_delta = 1 - F(2, 36)
        require(0 < weighted <= exact_delta < 1, "sharper conditional TV transfer")
    return len(q0), conditional


if __name__ == "__main__":
    constants()
    checks = [posterior_test(seed) for seed in (7, 11, 19)]
    print("simultaneous transcript ratios", sum(r for r, _ in checks))
    print("single-pool conditional laws", sum(r for _, r in checks))
