"""只用 Python 标准库核对固定顺序零错误模型下的两行有限系数。

所有计算均为整数或有理数。按第 6 节的概率不等式和第 5 节的生日上界
验证数值部分，不把有限数值检查当作概率引理的证明。
"""

from fractions import Fraction as F


def check(condition, description):
    if not condition:
        raise ArithmeticError(description)


def tail(y, w):
    """直接积分 min(z,w)，保留两个分段。"""
    a = min(y, w)
    return 1 - y**2 / 4 - (a**2 / 2 + (y - a) * a) / 2


def area(w, b):
    """逐段用 Simpson 公式，二次多项式的积分是精确值。"""
    total = F(0)
    for left, right in ((F(0), w), (w, b)):
        mid = (left + right) / 2
        total += (right - left) * (
            tail(left, w) + 4 * tail(mid, w) + tail(right, w)
        ) / 6
    return total


def common_checks():
    # Machin 恒等式和反正切交错级数，分别向上、向下截断。
    x, y = F(1, 5), F(1, 239)
    pi_upper = 16 * (x - x**3 / 3 + x**5 / 5) - 4 * (y - y**3 / 3)
    check(pi_upper / 2 < F("1.2534") ** 2, "birthday comparison")
    # H_2(a) <= 2(1-a) + log_2(5/4)，由二元相对熵非负得到。
    check(F(5, 4) ** 3 < 2, "binary entropy intercept")
    # ln 2 = 2 atanh(1/3)，保留前两项作下界。
    ln2_lower = 2 * (F(1, 3) + F(1, 81))
    inv_u = F(1, 2**127)
    gamma_upper = 2 / (ln2_lower * (1 - inv_u) ** 2)
    check(gamma_upper < 3, "without-replacement entropy")
    # log_2(1-x) 在 [0,1/2] 上凹，端点连线等于 -2x。
    check(2 * inv_u < F(1, 2) and 4 * inv_u < F("0.001"), "log chord")


def check_budget(label, w, b, f_expected, area_expected, coefficient, targets):
    check(0 < w < b < 2, "integration range")
    f = tail(b, w)
    integral = area(w, b)
    check(f == f_expected, "tail at endpoint")
    check(integral == area_expected, "piecewise integral")
    check(integral == b - b**3 / 12 - w * b**2 / 4 + w**2 * b / 4 - w**3 / 12,
          "integral formula")
    for h, target in enumerate(targets, start=1):
        # 256 位素数阶 r 为奇数，R=(r-1)/h >= 2^(256-h)。
        inv_u = F(1, 2**127)
        lower_L = 256 - h - F("0.001")
        check((lower_L - 2) * f > F(1, 3) + F(1, h), "full coverage case")
        # 省略三个免费位置，另对 2m/(hR) 求和。
        loss = 3 + (b**2 + b * inv_u) / h
        check(loss < 7 and integral - 7 * inv_u > coefficient, "finite mean")
        check(w * lower_L - 4 * inv_u > target, "capacity comparison")
    print(f"{label}  w={w}  b={b}  f(b)={f}  area={integral}  "
          f"h=1: S/u>{targets[0]}  h=2: S/u>{targets[1]}")


def main():
    common_checks()
    check_budget("birthday", F("0.087"), F("1.9"),
                 F(66969, 4000000), F(15041274797, 12000000000),
                 F("1.25343"), (F(22), F(22)))
    check_budget("P1", F("0.41733"), F("1.662"),
                 F(247154089, 40000000000), F(4230182650318521, 4000000000000000),
                 F("1.05754566"), (F("106.41"), F(106)))
    check(F(22 * 2**127,8)>467*10**36, "birthday bytes")
    check(F(106 * 2**127, 8) > 225 * 10**37, "decimal bytes")


if __name__ == "__main__":
    main()
