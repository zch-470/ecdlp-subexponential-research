"""
Exploration script 4: Find the EXACT automorphism group preserving
  (1) r = (b*L + K0)/2
  (2) 4D = (b^2 - 1)*X^2 - Y^2
  (3) L, K0, X odd integers (so l, k, nu in Z)
  (4) sign (-1)^(l + nu)
and test ALL Zwegers cones (c1, c2) for the indefinite theta series!

Remember Zwegers's Theorem (Thesis Ch. 2):
For an indefinite binary/ternary quadratic form Q of signature (n-1, 1),
the indefinite theta sum
    sum_{v in L + alpha} (sgn(B(c1, v)) - sgn(B(c2, v))) * q^{Q(v)}
depends ONLY on the choice of negative-norm vectors c1, c2 (up to wall-crossing
ONLY when c1 or c2 crosses a lattice vector v with Q(v) = ... wait: NO!
Zwegers's theorem says the sum changes by a modular/theta difference if you move c1, c2,
UNLESS c2 = g(c1) for an automorphism g of (Q, L, alpha, sign)!!).
Let's check the EXACT automorphism g of our lattice and test symmetric cones (c1, g(c1))!
"""
from collections import defaultdict
import math
from test_theta_expansions import H_b_tate_eq126, T, SGN

def analyze_automorphism(b):
    print(f"\n=== Analyzing automorphisms for b = {b} ===")
    # Variables: (l, nu, k) in Z^3
    # L = 2l - 1, K0 = 2k + 1, X = K0 + 2*nu = 2k + 2*nu + 1, Y = L + b*K0
    # r = (b*L + K0)/2 = b*l + k - (b-1)/2
    # Wait: let's test the matrix for eps^k acting on (Y, X) while fixing r!
    # Since b*L + K0 = 2r (fixed) and L + b*K0 = Y:
    #   (b^2 - 1)*L  = 2*b*r - Y
    #   (b^2 - 1)*K0 = b*Y - 2*r
    # Wait: eps^1 sends (Y, X) -> (b*Y + (b^2-1)*X, Y + b*X).
    # What about NEGATING Y? (Y, X) -> (-Y, X)!
    #   -Y = -(L + b*K0). Does -Y == 2*b*r mod (b^2-1)?
    #   2*b*r + (-Y) = 2*b*r - (2*b*r - (b^2-1)*L) = (b^2-1)*L, no wait:
    #   -Y - 2*b*r = -4*b*r + (b^2-1)*L, NOT 0 mod (b^2-1)!
    # Wait: what about eps^1 WITH (Y, X) -> -(b*Y + (b^2-1)*X, Y + b*X)?
    # Let's check eps^2!
    #   Y' = (2*b^2 - 1)*Y + 2*b*(b^2 - 1)*X
    #   X' = 2*b*Y + (2*b^2 - 1)*X
    # Compute L', K0', nu' in terms of L, K0, nu!
    #   (b^2 - 1)*L' = 2*b*r - Y' = (2*b*r - Y) - 2*(b^2-1)*Y - 2*b*(b^2-1)*X
    #                = (b^2 - 1)*(L - 2*Y - 2*b*X)
    #   So L' = L - 2*Y - 2*b*X! (INTEGRAL AND ODD!!)
    #   (b^2 - 1)*K0' = b*Y' - 2*r = (b*Y - 2*r) + 2*b*(b^2-1)*Y + 2*b^2*(b^2-1)*X
    #                 = (b^2 - 1)*(K0 + 2*b*Y + 2*b^2*X)
    #   So K0' = K0 + 2*b*Y + 2*b^2*X! (INTEGRAL AND ODD!!)
    #   And nu' = (X' - K0') / 2!
    for l in range(-2, 3):
        for nu in range(-2, 3):
            for k in range(-2, 3):
                L = 2 * l - 1
                K0 = 2 * k + 1
                X = K0 + 2 * nu
                Y = L + b * K0
                r2 = b * L + K0
                E = T(l) + T(nu + 1) + nu * k

                # Apply eps^2:
                L2 = L - 2 * Y - 2 * b * X
                K02 = K0 + 2 * b * Y + 2 * b * b * X
                X2 = 2 * b * Y + (2 * b * b - 1) * X
                assert L2 % 2 != 0 and K02 % 2 != 0 and X2 % 2 != 0
                l2 = (L2 + 1) // 2
                k2 = (K02 - 1) // 2
                nu2 = (X2 - K02) // 2
                assert b * L2 + K02 == r2
                E2 = T(l2) + T(nu2 + 1) + nu2 * k2
                assert E2 == E, f"E mismatch: {E2} vs {E}"
                sgn1 = SGN(l + nu)
                sgn2 = SGN(l2 + nu2)
                if l == 0 and nu == 0 and k == 0:
                    print(f"  eps^2 on (0,0,0) -> ({l2}, {nu2}, {k2}), sign ratio = {sgn2 // sgn1}")
                assert sgn2 == sgn1, f"Sign changed! {sgn1} vs {sgn2} at {(l,nu,k)}"
    print(f"  VERIFIED: eps^2 preserves (r, E, lattice, AND sign (-1)^(l+nu)) IDENTICALLY!")

    # WAIT A SECOND! Check if there is a HALF-step (like reflection or -eps) that also preserves r, E, lattice!
    # Wait: what is the sign of (Y, X) -> (-b*Y - (b^2-1)*X, Y + b*X)? That has det = -1 (orientation reversing)!
    # Check what (Y, X) -> (Y', X') with Y' == 2*b*r mod (b^2-1) has solutions!
    # If Y' = A*Y + B*X, we need A*2*b*r + B*X == 2*b*r mod (b^2-1) for ALL r, X!
    # So (b^2 - 1) | B AND A == 1 mod (b^2 - 1) (since gcd(2b, b^2-1) = 1 or 2; wait: 2b*r is even, so A == 1 mod (b^2-1)/2)!
    # Check A = +/- 1, +/- b, +/- (2b^2 - 1):
    #   For eps: A = b. Does b == 1 mod (b^2-1)/2?
    #     b - 1 divides (b^2-1)/2 iff (b+1)/2 | 1 iff b = 1!
    #   What about -eps: A = -b. Does -b == 1 mod (b^2-1)/2?
    #     b + 1 divides (b^2-1)/2 iff (b-1)/2 | 1 iff b = 3! (Wait: for b = 3, (b^2-1)/2 = 4, and -3 == 1 mod 4!!)
    #   What about eps^2: A = 2b^2 - 1 = 2(b^2 - 1) + 1 == 1 mod (b^2 - 1) ALWAYS!!
    #
    # WAIT A SECOND!! CHECK WHAT THE ACTUAL TWO VECTORS c1, c2 OF tate.tex ARE!!
    # In tate.tex:
    #   chi(nu, k) = I[nu >= 0] - I[k < 0] = (sgn(2*nu + 0+) + sgn(2*k + 1)) / 2
    # Wait: 2*nu = X - K0, and 2*k + 1 = K0!
    # Let's express the two linear forms (2*nu) and (K0) in terms of (L, nu, k) and check their B(c, v)!!
    # Quadratic form: Q(L, K0, nu) = L^2 + 4*nu*(nu + K0) = L^2 + X^2 - K0^2.
    # Bilinear form: B(v1, v2) = L1*L2 + X1*X2 - K01*K02!
    # Look at the vectors c1, c2 in (L, K0, X) coordinates!
    #   Form 1: nu >= 0  <=>  X - K0 >= 0  <=>  B( (0, 1, 1), (L, K0, X) ) = X - K0 >= 0!
    #           WAIT: Q(c1) = 0^2 + 1^2 - 1^2 = 0 (NULL VECTOR c1 = (0, 1, 1)!!)!
    #   Form 2: K0 > 0   <=>  B( (0, -1, 0), (L, K0, X) ) = K0 > 0!
    #           WAIT: Q(c2) = 0^2 + 0^2 - (-1)^2 = -1 < 0 (NEGATIVE VECTOR c2 = (0, -1, 0)!!)!
    #
    # WAIT A SECOND!! LOOK AT B(v, w) = L1*L2 + X1*X2 - K01*K02!!
    # Let's check what happens when we apply a Lorentz boost in the (L, K0, X) space OR check
    # WHY tate.tex used c1 = (0, 1, 1) and c2 = (0, -1, 0)!!
    # Wait: in (L, K0, X) space, we MUST keep r = (b*L + K0)/2 CONSTANT!
    # The subspace r = 0 is spanned by:
    #   e1 = (1, -b, 0)   [has Q(e1) = 1 - b^2 = -(b^2 - 1) < 0!]
    #   e2 = (0,  0, 1)   [has Q(e2) = +1 > 0!]
    # Notice B(e1, e2) = 0!
    # Wait: in the (e1, e2)-plane (which IS the (Y, X)-plane! Because for r=0, Y = L + b*K0 = (1 - b^2)*L, wait:
    #   B( (L, K0, X), e1 ) = L + b*K0 = Y!!
    #   B( (L, K0, X), e2 ) = X!!
    # Check c1 = (0, 1, 1) projected to span(e1, e2):
    #   In (r=0)-plane, B(c1, v) = X - K0!
    #   Wait: K0 = (b*Y - 2*r)/(b^2 - 1), so X - K0 = X - b/(b^2-1)*Y + 2*r/(b^2-1)!
    #   As a vector in the (Y, X)-plane: c1_proj has (Y-coeff, X-coeff) = (-b/(b^2-1), 1)
    #     Wait: B((Y,X), (-b/(b^2-1), 1)) = X - b*Y/(b^2-1) => c1_proj = (b, 1) in (e1, e2) coordinates?!
    #     Check: B(v, b*e1 + (b^2-1)*e2) = b*Y + (b^2-1)*X? No, Q(e1) = -(b^2-1), so B(v, e1) = Y!
    #     Let's check: X - b*Y/(b^2-1) = B(v, e2 - (b/(b^2-1))*e1) = B(v, c1')!
    #     Compute Q(c1') = Q(e2) + (b/(b^2-1))^2 Q(e1) = 1 - b^2/(b^2-1) = -1/(b^2-1) < 0!!
    #   WHOA!! c1' IS STRICTLY TIMELIKE (NEGATIVE NORM) IN THE (r=0)-PLANE!!
    #   Check c2 = (0, -1, 0): B(c2, v) = K0 = (b*Y - 2*r)/(b^2 - 1), so c2' = (b/(b^2-1))*e1!
    #     Compute Q(c2') = (b/(b^2-1))^2 * (-(b^2-1)) = -b^2/(b^2-1) < 0!!
    #
    # WAIT A SECOND!! CHECK WHAT eps^1 DOES TO c2' = (b/(b^2-1))*e1!!
    # Normalize c2' -> e1 (slope Y = 0, i.e., X-coeff = 0, Y-coeff = 1).
    # Apply eps to e1 = (Y=1, X=0)?
    #   eps(e1) has B(v, eps(e1)) = b*Y - (b^2-1)*X!
    #   THAT IS LITERALLY -(b^2 - 1) * (X - b*Y/(b^2-1)) = -(b^2-1) * B(v, c1')!!
    # OH!! MY!! GOD!!
    # c1' IS LITERALLY eps(c2') (UP TO POSITIVE SCALAR)!!
    # WAIT: WHY DID eps^1 WORK IN tate.tex EVEN THOUGH eps^1 DOESN'T FIX THE LATTICE?!
    # CHECK THE REFLECTION: (L, K0, X) -> (-L, -K0, -X) OR (-L, K0, X)!!
    # Look at the parity of r: B(v, c1') = X - b*Y/(b^2-1) = X - K0 - 2*r/(b^2-1)!!
    # IN tate.tex, THE TWO LINEAR FORMS ARE:
    #   F1 = X - K0  =  (X - b*Y/(b^2-1)) + 2*r/(b^2-1)
    #   F2 = K0      =  (b*Y/(b^2-1))     - 2*r/(b^2-1)
    # Notice BOTH have the shift +/- 2*r/(b^2-1)!!
    print("  Checking Zwegers wall-crossing between (c2', c1') and (c_sym1, c_sym2)!")

def test_shifted_symmetric_cone(b, max_t):
    """
    HOLD ON! Look at what we just derived:
    In the (Y, X)-plane, the two forms in tate.tex are:
      F1(v) = (b^2 - 1)*X - b*Y + 2*r   (= (b^2 - 1)*(X - K0) = 2*(b^2-1)*nu)
      F2(v) = b*Y - 2*r                  (= (b^2 - 1)*K0)
    Notice they are centered at the VERTEX (X_0, Y_0) = (0, 2*r/b) where BOTH F1 = 0 and F2 = 0!
    Wait: what if we shift BOTH rays to the symmetric slopes +/- (b-1) AROUND THE SAME VERTEX (0, 2*r/b)?!
    Let Y_tilde = Y - 2*r/b = (L + b*K0) - (b*L + K0)/b = (b^2 - 1)/b * K0!!
    WAIT A SECOND!
      Y_tilde = ((b^2 - 1)/b) * K0!!
    So in (X, Y_tilde) coordinates:
      F2 = b * Y_tilde  (i.e. K0 > 0)
      F1 = (b^2 - 1)*X - b*Y_tilde  (i.e. X - K0 >= 0)
    Let's test rotating the cone by ANY hyperbolic angle alpha around (0, 2*r/b)
    (i.e. replacing c2' -> boost(-alpha)(c2') and c1' -> boost(-alpha)(c1'))!
    Wait: in (K0, nu) coordinates, Y_tilde = (b^2-1)/b * K0, X = K0 + 2*nu!
    Wait: DOES shifting the rays by boost(-alpha) around (0, 2*r/b) preserve the sum?!
    LET'S TEST IT RIGHT NOW IN PYTHON!!
    """
    H_ref = H_b_tate_eq126(b, max_t)
    # In (Y_tilde, X) coordinates:
    # Let u = b*Y_tilde = (b^2 - 1)*K0, v = (b^2 - 1)*X.
    # Wait: the quadratic form on (Y_tilde, X) is NOT (b^2-1)X^2 - Y_tilde^2, it's (b^2-1)X^2 - (Y_tilde + 2r/b)^2!
    # Wait: test BOTH:
    #  Test A: boost by -1/2 log(eps) around (0, 0) WITH the eps^2 fundamental domain [-log(eps), +log(eps)] (divide by 2)!
    #  Test B: boost by -1/2 log(eps) around (0, 2r/b)!
    #
    # WAIT A SECOND!! READ TEST A AGAIN!!
    # Since eps^2 PRESERVES (r, E, lattice, AND sign (-1)^(l+nu)) IDENTICALLY:
    # Any cone of hyperbolic angle 2*log(eps) = [alpha, alpha + 2*log(eps)] centered at (0, 0)
    # MUST give a sum INDEPENDENT of alpha (Wait: up to constant/2)!!
    # Let's TEST Test A: cone of width 2*log(eps) = [-log(eps), +log(eps)] around (0,0), divided by 2!
    # Wait: at angle +/- log(eps), slope is +/- (b^2 - 1)/b, so:
    #   a1 = (b^2 - 1)*X + b*Y
    #   a2 = (b^2 - 1)*X - b*Y
    # Wait: test what that sum equals!
    max_X = int(2 * b * math.sqrt(max_t + 1)) + 5
    max_L = int(math.sqrt(8 * (max_t + 1))) + 5

    # First test Test B (symmetric around (0, 2r/b)):
    #   Y_tilde = (b^2-1)/b * K0.
    #   Symmetric slopes +/- (b-1) for Y_tilde vs X:
    #   |Y_tilde| <= (b-1)*X  <=>  (b^2 - 1)/b * |K0| <= (b-1)*X  <=>  (b + 1)*|K0| <= b*X!
    #   Check: (b+1)*K0 <= b*(K0 + 2*nu) <=> K0 <= 2*b*nu!
    #          -(b+1)*K0 <= b*(K0 + 2*nu) <=> -(2b+1)*K0 <= 2*b*nu!
    resB = defaultdict(lambda: defaultdict(int))
    max_kB, max_nuB = 0, 0
    # Bound: E = T_l + (X^2 - K0^2)/8 <= max_t.
    # If |K0| <= (b/(b+1)) * |X|, then X^2 - K0^2 >= X^2 * (1 - b^2/(b+1)^2) = X^2 * (2b+1)/(b+1)^2!
    # So X^2 <= 8*(max_t+1) * (b+1)^2 / (2b+1) ~ 4*b*max_t!
    # OH!! MY!! GOD!! LOOK AT THAT BOUND FOR TEST B:
    #   X^2 - K0^2 >= (2b+1)/(b+1)^2 * X^2  =>  |X| <= O(sqrt(b*K)) = O(Y^{3/2})!!
    #   AND |K0| <= |X| = O(Y^{3/2}), AND |nu| <= |X| = O(Y^{3/2}), AND |L| <= sqrt(8K) = O(Y)!!
    max_XB = int(math.sqrt(8 * (max_t + 2) * (b + 1) ** 2 / (2 * b + 1))) + 5
    for L in range(-max_L, max_L + 1):
        if L % 2 == 0:
            continue
        l = (L + 1) // 2
        tl = T(l)
        if tl > max_t:
            continue
        for X in range(-max_XB, max_XB + 1):
            if X % 2 == 0:
                continue
            limK = (b * abs(X)) // (b + 1) + 1
            for K0 in range(-limK, limK + 1):
                if K0 % 2 == 0:
                    continue
                # a1 = b*X + (b+1)*K0, a2 = b*X - (b+1)*K0
                a1 = b * X + (b + 1) * K0
                a2 = b * X - (b + 1) * K0
                chi = (1 if a1 > 0 else 0) - (1 if a2 <= 0 else 0)
                if chi == 0:
                    continue
                k = (K0 - 1) // 2
                nu = (X - K0) // 2
                E = tl + T(nu + 1) + nu * k
                if 0 <= E <= max_t:
                    resB[E][b * l + k] += SGN(l + nu) * chi
                    max_kB = max(max_kB, abs(k))
                    max_nuB = max(max_nuB, abs(nu))
    cleanB = {tt: {z: c for z, c in zd.items() if c != 0} for tt, zd in resB.items() if any(c != 0 for c in zd.values())}
    print(f"  Test B (b={b}, K={max_t}): MATCH={cleanB == H_ref} | max|k|={max_kB}, max|nu|={max_nuB}")
    if cleanB != H_ref:
        diffs = []
        for tt in range(min(4, max_t + 1)):
            d1, d2 = cleanB.get(tt, {}), H_ref.get(tt, {})
            for z in sorted(set(d1) | set(d2)):
                if d1.get(z, 0) != d2.get(z, 0):
                    diffs.append((tt, z, d1.get(z, 0), d2.get(z, 0)))
        print(f"    Test B diffs: {diffs[:10]}")

if __name__ == "__main__":
    for b in [3, 5, 7]:
        analyze_automorphism(b)
        test_shifted_symmetric_cone(b, 20)
