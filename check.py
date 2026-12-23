r"""Deterministic, self-contained rigorous verifier for PC-090440:
Rigorous lower bound R_inst = 1.03 on the radial-orbit-instability threshold
of the Osipkov-Merritt Plummer sphere, certified growth-rate enclosures,
and analytic companion bounds.

Requirements: Python 3 standard library only (zero external packages).
All numerical claims are certified using 80-bit exact integer fixed-point
directed-rounding interval arithmetic (Iv) and 2nd-order Taylor jets (Jet2).
Output is strictly deterministic and machine-independent (byte-identical
across runs and CPU counts).
"""
import math
import os
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

# =============================================================================
# 1. Exact 80-Bit Fixed-Point Interval Arithmetic (Iv) and 2nd-Order Jets
# =============================================================================
BITS = 80
ONE = 1 << BITS
MASK = ONE - 1
HALF = ONE >> 1


def iv_int(n):
    v = n << BITS
    return (v, v)


def iv_frac(p, q):
    if q < 0:
        p, q = -p, -q
    num = p << BITS
    return (num // q, -((-num) // q))


def iv_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def iv_sub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def iv_neg(x):
    return (-x[1], -x[0])


def iv_scale_int(x, k):
    if k >= 0:
        return (x[0] * k, x[1] * k)
    return (x[1] * k, x[0] * k)


def iv_mul(x, y):
    a, b = x
    c, d = y
    if a >= 0 and c >= 0:
        return ((a * c) >> BITS, ((b * d) + MASK) >> BITS)
    p1 = a * c
    p2 = a * d
    p3 = b * c
    p4 = b * d
    lo = p1 if p1 < p2 else p2
    if p3 < lo:
        lo = p3
    if p4 < lo:
        lo = p4
    hi = p1 if p1 > p2 else p2
    if p3 > hi:
        hi = p3
    if p4 > hi:
        hi = p4
    return (lo >> BITS, (hi + MASK) >> BITS)


def iv_sqr(x):
    a, b = x
    if a >= 0:
        return ((a * a) >> BITS, ((b * b) + MASK) >> BITS)
    if b <= 0:
        return ((b * b) >> BITS, ((a * a) + MASK) >> BITS)
    m = -a if -a > b else b
    return (0, ((m * m) + MASK) >> BITS)


def iv_div(x, y):
    c, d = y
    if c <= 0 <= d:
        raise ZeroDivisionError("Interval division by interval containing 0")
    a, b = x
    if a >= 0 and c > 0:
        return ((a << BITS) // d, -((-(b << BITS)) // c))
    q1 = (a << BITS) // c
    q2 = (a << BITS) // d
    q3 = (b << BITS) // c
    q4 = (b << BITS) // d
    r1 = -((-(a << BITS)) // c)
    r2 = -((-(a << BITS)) // d)
    r3 = -((-(b << BITS)) // c)
    r4 = -((-(b << BITS)) // d)
    lo = q1 if q1 < q2 else q2
    if q3 < lo:
        lo = q3
    if q4 < lo:
        lo = q4
    hi = r1 if r1 > r2 else r2
    if r3 > hi:
        hi = r3
    if r4 > hi:
        hi = r4
    return (lo, hi)


def iv_sqrt(x):
    a, b = x
    if a < 0:
        raise ValueError(f"iv_sqrt of negative interval: {iv_to_float(x)}")
    lo = math.isqrt(a << BITS)
    hi = math.isqrt(b << BITS)
    if hi * hi < (b << BITS):
        hi += 1
    return (lo, hi)


def iv_to_float(x):
    return (x[0] / ONE, x[1] / ONE)


def iv_fmt_lo(x_int, digits=7):
    """Decimal string rounded strictly DOWN (exact lower bound) to `digits` places."""
    scale = 10 ** digits
    neg = x_int < 0
    if not neg:
        v = (x_int * scale) >> BITS
        return f"{v // scale}.{v % scale:0{digits}d}"
    # Floor for negative number: -ceil(|x|*scale)
    v = ((-x_int) * scale + MASK) >> BITS
    return f"-{v // scale}.{v % scale:0{digits}d}"


def iv_fmt_hi(x_int, digits=7):
    """Decimal string rounded strictly UP (exact upper bound) to `digits` places."""
    scale = 10 ** digits
    if x_int >= 0:
        v = (x_int * scale + MASK) >> BITS
        return f"{v // scale}.{v % scale:0{digits}d}"
    v = ((-x_int) * scale) >> BITS
    if v == 0:
        return f"0.{'0' * digits}"
    return f"-{v // scale}.{v % scale:0{digits}d}"


# Certify pi via Machin's formula: pi/4 = 4*arctan(1/5) - arctan(1/239)
def _iv_arctan_inv(m):
    s = (0, 0)
    m2 = m * m
    p = m
    for k in range(40):
        term = iv_frac(1, (2 * k + 1) * p)
        if k % 2 == 0:
            s = iv_add(s, term)
        else:
            s = iv_sub(s, term)
        p *= m2
    rem = iv_frac(1, 81 * p)
    return (s[0] - rem[1], s[1] + rem[1])


PI = iv_scale_int(iv_sub(iv_scale_int(_iv_arctan_inv(5), 4), _iv_arctan_inv(239)), 4)
TWO_PI = iv_scale_int(PI, 2)
TWO_PI_SQ = iv_sqr(TWO_PI)
THREE_PI = iv_scale_int(PI, 3)
HALF_PI = (PI[0] >> 1, (PI[1] + 1) >> 1)
SQRT2 = iv_sqrt(iv_int(2))
INV12 = iv_frac(1, 12)
INV96 = iv_frac(1, 96)
THREE_Q = iv_frac(3, 4)
THREE_PI_OVER_2 = iv_mul(TWO_PI, THREE_Q)
FP_PREF = iv_div(iv_int(3), iv_mul(iv_scale_int(SQRT2, 2), iv_mul(iv_sqr(PI), PI)))

INV_FACT = []
_f = 1
for _k in range(27):
    if _k > 1:
        _f *= _k
    INV_FACT.append(iv_frac(1, _f))


def _sin_cos_taylor26(r):
    """Exact 26-term Taylor enclosure of (sin(r), cos(r)) for |r| <= 1."""
    assert r[0] >= -ONE and r[1] <= ONE
    r2 = iv_sqr(r)
    c_acc = INV_FACT[24]
    s_acc = INV_FACT[25]
    for k in range(11, -1, -1):
        c_acc = iv_sub(INV_FACT[2 * k], iv_mul(r2, c_acc))
        s_acc = iv_sub(INV_FACT[2 * k + 1], iv_mul(r2, s_acc))
    s_val = iv_mul(r, s_acc)
    rem = INV_FACT[26][1]
    return (
        (max(-ONE, s_val[0] - rem), min(ONE, s_val[1] + rem)),
        (max(-ONE, c_acc[0] - rem), min(ONE, c_acc[1] + rem)),
    )


# 256-entry Machin-certified trig table at k*pi/128 (|r| <= pi/256 < 1/75, r^10/10! < 2^{-84})
STEP_PI = (PI[0] >> 7, (PI[1] + 127) >> 7)
STEP_MID = (STEP_PI[0] + STEP_PI[1]) >> 1
_SIN_TAB = [None] * 256
_COS_TAB = [None] * 256
for _idx in range(256):
    _q = (_idx + 32) // 64
    _rem_k = _idx - _q * 64
    _s0, _c0 = _sin_cos_taylor26(iv_scale_int(STEP_PI, _rem_k))
    _m = _q & 3
    if _m == 0:
        _SIN_TAB[_idx], _COS_TAB[_idx] = _s0, _c0
    elif _m == 1:
        _SIN_TAB[_idx], _COS_TAB[_idx] = _c0, iv_neg(_s0)
    elif _m == 2:
        _SIN_TAB[_idx], _COS_TAB[_idx] = iv_neg(_s0), iv_neg(_c0)
    else:
        _SIN_TAB[_idx], _COS_TAB[_idx] = iv_neg(_c0), _s0

_IF2, _IF3, _IF4, _IF5 = INV_FACT[2], INV_FACT[3], INV_FACT[4], INV_FACT[5]
_IF6, _IF7, _IF8, _IF9 = INV_FACT[6], INV_FACT[7], INV_FACT[8], INV_FACT[9]
_MAX_R_SMALL = ONE // 75


def iv_sin_cos_pt(x_int):
    """Rigorous 80-bit (sin(x), cos(x)) for exact scaled integer x = x_int / 2^BITS."""
    if x_int >= 0:
        q = (x_int + (STEP_MID >> 1)) // STEP_MID
    else:
        q = -((-x_int + (STEP_MID >> 1)) // STEP_MID)
    if q >= 0:
        r0 = x_int - q * STEP_PI[1]
        r1 = x_int - q * STEP_PI[0]
    else:
        r0 = x_int - q * STEP_PI[0]
        r1 = x_int - q * STEP_PI[1]
    if -_MAX_R_SMALL <= r0 and r1 <= _MAX_R_SMALL:
        r = (r0, r1)
        r2 = iv_sqr(r)
        c_acc = iv_sub(_IF6, iv_mul(r2, _IF8))
        c_acc = iv_sub(_IF4, iv_mul(r2, c_acc))
        c_acc = iv_sub(_IF2, iv_mul(r2, c_acc))
        c_acc = iv_sub((ONE, ONE), iv_mul(r2, c_acc))
        c_sm = (c_acc[0] - 1 if c_acc[0] - 1 > -ONE else -ONE, c_acc[1] + 1 if c_acc[1] + 1 < ONE else ONE)
        s_acc = iv_sub(_IF7, iv_mul(r2, _IF9))
        s_acc = iv_sub(_IF5, iv_mul(r2, s_acc))
        s_acc = iv_sub(_IF3, iv_mul(r2, s_acc))
        s_acc = iv_sub((ONE, ONE), iv_mul(r2, s_acc))
        s_val = iv_mul(r, s_acc)
        s_sm = (s_val[0] - 1 if s_val[0] - 1 > -ONE else -ONE, s_val[1] + 1 if s_val[1] + 1 < ONE else ONE)
        idx = q & 255
        st, ct = _SIN_TAB[idx], _COS_TAB[idx]
        s_out = iv_add(iv_mul(st, c_sm), iv_mul(ct, s_sm))
        c_out = iv_sub(iv_mul(ct, c_sm), iv_mul(st, s_sm))
        return (
            (s_out[0] if s_out[0] > -ONE else -ONE, s_out[1] if s_out[1] < ONE else ONE),
            (c_out[0] if c_out[0] > -ONE else -ONE, c_out[1] if c_out[1] < ONE else ONE),
        )
    hp_mid = (HALF_PI[0] + HALF_PI[1]) >> 1
    q2 = (x_int + (hp_mid >> 1)) // hp_mid if x_int >= 0 else -((-x_int + (hp_mid >> 1)) // hp_mid)
    r = iv_sub((x_int, x_int), iv_scale_int(HALF_PI, q2))
    s, c = _sin_cos_taylor26(r)
    m = q2 & 3
    if m == 0:
        return s, c
    if m == 1:
        return c, iv_neg(s)
    if m == 2:
        return iv_neg(s), iv_neg(c)
    return iv_neg(c), s


def iv_sin_cos(x):
    """Sharp rigorous (sin(x), cos(x)) for any interval x = (a, b)."""
    a, b = x
    if a == b:
        return iv_sin_cos_pt(a)
    if b - a >= TWO_PI[0]:
        return ((-ONE, ONE), (-ONE, ONE))
    sa, ca = iv_sin_cos_pt(a)
    sb, cb = iv_sin_cos_pt(b)
    s_lo = sa[0] if sa[0] < sb[0] else sb[0]
    s_hi = sa[1] if sa[1] > sb[1] else sb[1]
    c_lo = ca[0] if ca[0] < cb[0] else cb[0]
    c_hi = ca[1] if ca[1] > cb[1] else cb[1]
    k_lo = (a // HALF_PI[1]) - 1 if a >= 0 else (a // HALF_PI[0]) - 1
    k_hi = (b // HALF_PI[0]) + 1 if b >= 0 else (b // HALF_PI[1]) + 1
    for k in range(k_lo, k_hi + 1):
        kp = iv_scale_int(HALF_PI, k)
        if kp[1] >= a and kp[0] <= b:
            m = k & 3
            if m == 0:
                c_hi = ONE
            elif m == 1:
                s_hi = ONE
            elif m == 2:
                c_lo = -ONE
            else:
                s_lo = -ONE
    return ((s_lo, s_hi), (c_lo, c_hi))


# 2nd-order Taylor Jets: (f0, f1, f2) representing f(t) = f0 + f1*(t-t0) + f2*(t-t0)^2
def j_const(c):
    return (c, (0, 0), (0, 0))


def j_var(x):
    return (x, (ONE, ONE), (0, 0))


def j_add(a, b):
    return (iv_add(a[0], b[0]), iv_add(a[1], b[1]), iv_add(a[2], b[2]))


def j_sub(a, b):
    return (iv_sub(a[0], b[0]), iv_sub(a[1], b[1]), iv_sub(a[2], b[2]))


def j_scale_iv(a, c):
    return (iv_mul(a[0], c), iv_mul(a[1], c), iv_mul(a[2], c))


def j_scale_int(a, k):
    return (iv_scale_int(a[0], k), iv_scale_int(a[1], k), iv_scale_int(a[2], k))


def j_mul(a, b):
    a0, a1, a2 = a
    b0, b1, b2 = b
    return (
        iv_mul(a0, b0),
        iv_add(iv_mul(a0, b1), iv_mul(a1, b0)),
        iv_add(iv_add(iv_mul(a0, b2), iv_mul(a1, b1)), iv_mul(a2, b0)),
    )


def j_sqr(a):
    a0, a1, a2 = a
    return (
        iv_sqr(a0),
        iv_scale_int(iv_mul(a0, a1), 2),
        iv_add(iv_scale_int(iv_mul(a0, a2), 2), iv_sqr(a1)),
    )


def j_div(a, b):
    b0, b1, b2 = b
    q0 = iv_div(a[0], b0)
    q1 = iv_div(iv_sub(a[1], iv_mul(q0, b1)), b0)
    q2 = iv_div(iv_sub(iv_sub(a[2], iv_mul(q1, b1)), iv_mul(q0, b2)), b0)
    return (q0, q1, q2)


def j_sqrt(a):
    a0, a1, a2 = a
    s0 = iv_sqrt(a0)
    two_s0 = iv_scale_int(s0, 2)
    s1 = iv_div(a1, two_s0)
    s2 = iv_div(iv_sub(a2, iv_sqr(s1)), two_s0)
    return (s0, s1, s2)


def j_sin_cos(a):
    a0, a1, a2 = a
    s0, c0 = iv_sin_cos(a0)
    a1_sq = iv_sqr(a1)
    half_a1_sq = (a1_sq[0] >> 1, (a1_sq[1] + 1) >> 1)
    s1 = iv_mul(c0, a1)
    c1 = iv_neg(iv_mul(s0, a1))
    s2 = iv_sub(iv_mul(c0, a2), iv_mul(s0, half_a1_sq))
    c2 = iv_neg(iv_add(iv_mul(s0, a2), iv_mul(c0, half_a1_sq)))
    return (s0, s1, s2), (c0, c1, c2)


# =============================================================================
# 2. Test Potential Norm, Polynomial Evaluators, and Bit-Exact Theta Panels
# =============================================================================
def u_poly_to_monomial(b_list):
    """Expand psi^2 * sum_{m>=0} b_m (1 - psi)^m into {k: int_coeff}."""
    res = {}
    for m, bm in enumerate(b_list):
        if bm == 0:
            continue
        for j in range(m + 1):
            c = bm * ((-1) ** j) * math.comb(m, j)
            k = 2 + j
            res[k] = res.get(k, 0) + c
    return res


def exact_H1_norm2_iv(coeffs_dict):
    """Exact ||phi Y_{2,0}||^2_{Hdot^1} = q_rat + q_invpi / pi."""
    def B_over_4pi(m):
        if m % 2 == 0:
            j = m // 2
            num = 3
            for t in range(1, 2 * j, 2):
                num *= t
            den = 32 * (1 << j) * math.factorial(j + 2)
            return Fraction(num, den), Fraction(0)
        j = (m - 1) // 2
        num = 3 * (1 << j) * math.factorial(j)
        den = 4
        for t in range(1, 2 * j + 6, 2):
            den *= t
        return Fraction(0), Fraction(num, den)

    q_rat = Fraction(0)
    q_invpi = Fraction(0)
    items = list(coeffs_dict.items())
    for k1, c1 in items:
        for k2, c2 in items:
            cc = Fraction(c1 * c2)
            r1, p1 = B_over_4pi(k1 + k2 - 2)
            r2, p2 = B_over_4pi(k1 + k2)
            r3, p3 = B_over_4pi(k1 + k2 + 2)
            w1 = k1 * k2 + 6
            w2 = -(k1 * (k2 + 2) + k2 * (k1 + 2))
            w3 = (k1 + 2) * (k2 + 2)
            q_rat += cc * (w1 * r1 + w2 * r2 + w3 * r3)
            q_invpi += cc * (w1 * p1 + w2 * p2 + w3 * p3)
    norm_iv = iv_add(
        iv_frac(q_rat.numerator, q_rat.denominator),
        iv_div(iv_frac(q_invpi.numerator, q_invpi.denominator), PI),
    )
    return q_rat, q_invpi, norm_iv


def eval_Q_iv(psi_iv, b_list):
    u = iv_sub((ONE, ONE), psi_iv)
    acc = iv_int(b_list[-1])
    for bm in reversed(b_list[:-1]):
        acc = iv_add(iv_int(bm), iv_mul(u, acc))
    return acc


def eval_Q_jet(psi_j, b_list):
    u_j = j_sub(j_const((ONE, ONE)), psi_j)
    acc = j_const(iv_int(b_list[-1]))
    for bm in reversed(b_list[:-1]):
        acc = j_add(j_const(iv_int(bm)), j_mul(u_j, acc))
    return acc


def compute_M_phi(b_list, n_sub=200):
    """Rigorous upper bound on M_phi = sup_{psi in [0, 1]} (1 - psi^2)^2 * psi^2 * Q(psi)^2."""
    m_hi = 0
    for k in range(n_sub):
        psi_iv = (iv_frac(k, n_sub)[0], iv_frac(k + 1, n_sub)[1])
        q_iv = eval_Q_iv(psi_iv, b_list)
        val = iv_mul(iv_sqr(iv_sub((ONE, ONE), iv_sqr(psi_iv))), iv_mul(iv_sqr(psi_iv), iv_sqr(q_iv)))
        if val[1] > m_hi:
            m_hi = val[1]
    return m_hi


def make_theta_panels(n_th, cluster_pi=False):
    """Bit-exact partition of [0, pi]: interior breakpoints are exact multiples of 8 ULPs,
    so midpoints and quarter-points are exact integers; final panel ends strictly at PI."""
    pts = [0]
    for k in range(1, n_th):
        if not cluster_pi:
            raw = (k * PI[0]) // n_th
        else:
            frac = Fraction(1) - Fraction(n_th - k, n_th) ** 2
            raw = iv_mul(PI, iv_frac(frac.numerator, frac.denominator))[0]
        pt = raw & ~7  # divisible by 8 => exact (a+b)/2, (a+b)/4, (3a+b)/4, (3a+b)/8
        assert pt > pts[-1] and pt < PI[0]
        pts.append(pt)
    panels = []
    for k in range(n_th):
        a_pt = pts[k]
        if k < n_th - 1:
            b_pt = pts[k + 1]
            pan_iv = (a_pt, b_pt)
            h_iv = (b_pt - a_pt, b_pt - a_pt)
            m_pt = (a_pt + b_pt) >> 1
            q_pt = (a_pt + m_pt) >> 1
            sm_h, cm_h = iv_sin_cos_pt(m_pt >> 1)
            sq_h, cq_h = iv_sin_cos_pt(q_pt >> 1)
            sm, _ = iv_sin_cos_pt(m_pt)
        else:
            pan_iv = (a_pt, PI[1])
            h_iv = (PI[0] - a_pt, PI[1] - a_pt)
            m_iv = ((a_pt + PI[0]) >> 1, (a_pt + PI[1] + 1) >> 1)
            q_iv = ((3 * a_pt + PI[0]) >> 2, (3 * a_pt + PI[1] + 3) >> 2)
            sm_h, cm_h = iv_sin_cos((m_iv[0] >> 1, (m_iv[1] + 1) >> 1))
            sq_h, cq_h = iv_sin_cos((q_iv[0] >> 1, (q_iv[1] + 1) >> 1))
            sm, _ = iv_sin_cos(m_iv)
        sp_h, cp_h = iv_sin_cos((pan_iv[0] >> 1, (pan_iv[1] + 1) >> 1))
        sp, _ = iv_sin_cos(pan_iv)
        th_j = j_var(pan_iv)
        sh_j, ch_j = j_sin_cos(j_scale_iv(th_j, (HALF, HALF)))
        sh2_j = j_sqr(sh_j)
        ch2_j = j_sqr(ch_j)
        sth_j, _ = j_sin_cos(th_j)
        panels.append({
            "iv": pan_iv, "h": h_iv,
            "sm_h": sm_h, "cm_h": cm_h, "sq_h": sq_h, "cq_h": cq_h, "sm": sm,
            "sp_h": sp_h, "cp_h": cp_h, "sp": sp,
            "sh2_j": sh2_j, "ch2_j": ch2_j, "sth_j": sth_j,
        })
    return panels


# =============================================================================
# 3. Smooth (p1, u) Coordinate Map & Zero-Gap Analytic Boundary Bounds
# =============================================================================
def qnum_pt(p1_val, y_val, a_iv):
    p1 = (p1_val, p1_val)
    y2 = iv_sqr((y_val, y_val))
    p2 = iv_sub((ONE, ONE), y2)
    p1p2 = iv_mul(p1, p2)
    return iv_sub(
        iv_mul(p1p2, iv_add((ONE, ONE), p1p2)),
        iv_mul(a_iv, iv_mul(iv_sub((ONE, ONE), iv_sqr(p1)), iv_mul(y2, iv_add((ONE, ONE), p2)))),
    )


def geom_point(p1_iv, u_iv, a_iv, region):
    one = (ONE, ONE)
    one_m_p1 = iv_sub(one, p1_iv)
    one_p_p1 = iv_add(one, p1_iv)
    p1_sq = iv_sqr(p1_iv)
    one_m_p1sq = iv_mul(one_m_p1, one_p_p1)
    if region == "A":
        w = u_iv
        w2 = iv_sqr(w)
        v = iv_sub(one, w2)
        C = iv_mul(a_iv, one_m_p1sq)
        A = iv_add(p1_sq, C)
        disc = iv_add(p1_sq, iv_scale_int(iv_mul(A, C), 4))
        sq_disc = iv_sqrt(disc)
        p2q = iv_div(iv_scale_int(C, 2), iv_add(p1_iv, sq_disc))
        ym2 = iv_div(iv_scale_int(iv_mul(p1_iv, one_p_p1), 2), iv_add(iv_add(iv_scale_int(A, 2), p1_iv), sq_disc))
        ym = iv_sqrt(ym2)
        y = iv_mul(v, ym)
        jac_u = iv_scale_int(iv_mul(w, ym), 2)
        y2 = iv_sqr(y)
        p2 = iv_sub(one, y2)
        p2_m_p1 = iv_sub(p2, p1_iv)
        s = iv_add(p1_iv, p2)
        two_m_w2 = iv_sub(iv_int(2), w2)
        Q_tilde = iv_div(iv_mul(iv_mul(ym2, two_m_w2), iv_add(iv_mul(A, iv_add(p2, p2q)), p1_iv)), s)
        Q = iv_mul(w2, Q_tilde)
        sqrt_Q = iv_mul(w, iv_sqrt(Q_tilde))
        return y, y2, p2, p2_m_p1, s, jac_u, Q, sqrt_Q
    v = u_iv
    ym = iv_sqrt(one_m_p1)
    y = iv_mul(v, ym)
    jac_u = ym
    y2 = iv_sqr(y)
    p2 = iv_sub(one, y2)
    p2_m_p1 = iv_mul(one_m_p1, iv_sub(one, iv_sqr(v)))
    s = iv_add(p1_iv, p2)
    p1p2 = iv_mul(p1_iv, p2)
    Q_num = iv_sub(iv_mul(p1p2, iv_add(one, p1p2)), iv_mul(a_iv, iv_mul(one_m_p1sq, iv_mul(y2, iv_add(one, p2)))))
    qn_lo = qnum_pt(p1_iv[0], y[1], a_iv)[0]
    qn_hi = qnum_pt(p1_iv[1], y[0], a_iv)[1]
    Q_num = (max(Q_num[0], qn_lo), min(Q_num[1], qn_hi))
    assert Q_num[0] > 0
    Q = iv_div(Q_num, s)
    return y, y2, p2, p2_m_p1, s, jac_u, Q, iv_sqrt(Q)


def geom_jet(p1_j, u_j, a_j, region):
    j1 = j_const((ONE, ONE))
    one_m_p1_j = j_sub(j1, p1_j)
    one_p_p1_j = j_add(j1, p1_j)
    p1_sq_j = j_sqr(p1_j)
    one_m_p1sq_j = j_mul(one_m_p1_j, one_p_p1_j)
    if region == "A":
        w_j = u_j
        w2_j = j_sqr(w_j)
        v_j = j_sub(j1, w2_j)
        C_j = j_mul(a_j, one_m_p1sq_j)
        A_j = j_add(p1_sq_j, C_j)
        disc_j = j_add(p1_sq_j, j_scale_int(j_mul(A_j, C_j), 4))
        sq_disc_j = j_sqrt(disc_j)
        p2q_j = j_div(j_scale_int(C_j, 2), j_add(p1_j, sq_disc_j))
        ym2_j = j_div(j_scale_int(j_mul(p1_j, one_p_p1_j), 2), j_add(j_add(j_scale_int(A_j, 2), p1_j), sq_disc_j))
        ym_j = j_sqrt(ym2_j)
        y_j = j_mul(v_j, ym_j)
        jac_u_j = j_scale_int(j_mul(w_j, ym_j), 2)
        y2_j = j_sqr(y_j)
        p2_j = j_sub(j1, y2_j)
        p2_m_p1_j = j_sub(p2_j, p1_j)
        s_j = j_add(p1_j, p2_j)
        two_m_w2_j = j_sub(j_const(iv_int(2)), w2_j)
        Q_tilde_j = j_div(j_mul(j_mul(ym2_j, two_m_w2_j), j_add(j_mul(A_j, j_add(p2_j, p2q_j)), p1_j)), s_j)
        Q_j = j_mul(w2_j, Q_tilde_j)
        sqrt_Q_j = j_mul(w_j, j_sqrt(Q_tilde_j))
        return y_j, y2_j, p2_j, p2_m_p1_j, s_j, jac_u_j, Q_j, sqrt_Q_j
    v_j = u_j
    ym_j = j_sqrt(one_m_p1_j)
    y_j = j_mul(v_j, ym_j)
    jac_u_j = ym_j
    y2_j = j_sqr(y_j)
    p2_j = j_sub(j1, y2_j)
    p2_m_p1_j = j_mul(one_m_p1_j, j_sub(j1, j_sqr(v_j)))
    s_j = j_add(p1_j, p2_j)
    p1p2_j = j_mul(p1_j, p2_j)
    qnum = j_sub(j_mul(p1p2_j, j_add(j1, p1p2_j)), j_mul(a_j, j_mul(one_m_p1sq_j, j_mul(y2_j, j_add(j1, p2_j)))))
    qn_lo = qnum_pt(p1_j[0][0], y_j[0][1], a_j[0])[0]
    qn_hi = qnum_pt(p1_j[0][1], y_j[0][0], a_j[0])[1]
    assert qn_lo > 0
    qnum_c = ((max(qnum[0][0], qn_lo), min(qnum[0][1], qn_hi)), qnum[1], qnum[2])
    Q_j = j_div(qnum_c, s_j)
    return y_j, y2_j, p2_j, p2_m_p1_j, s_j, jac_u_j, Q_j, j_sqrt(Q_j)


def analytic_Wneg_box_ub(p1_iv, y_iv, a_iv, lam_iv, M_phi_hi):
    """Analytic, zero-quadrature upper bound on |W_-(p1, y)| on p1_iv x y_iv."""
    qn_hi = qnum_pt(p1_iv[1], y_iv[0], a_iv)[1]
    if qn_hi <= 0:
        return 0
    y2 = iv_sqr(y_iv)
    p2 = iv_sub((ONE, ONE), y2)
    if p2[1] <= p1_iv[0]:
        return 0
    s = iv_add(p1_iv, p2)
    one_m_p1 = iv_sub((ONE, ONE), p1_iv)
    one_p_p1 = iv_add((ONE, ONE), p1_iv)
    one_p_p2 = iv_add((ONE, ONE), p2)
    p1p2 = iv_mul(p1_iv, p2)
    one_p_p1p2 = iv_add((ONE, ONE), p1p2)
    neg_psi0 = iv_div(one_p_p1p2, s)
    one_m_psi0 = iv_div(iv_mul(one_p_p1, one_p_p2), s)
    L = iv_mul(y_iv, iv_sqrt(iv_scale_int(iv_mul(one_m_psi0, one_m_p1), 2)))
    aL = iv_mul(a_iv, L)

    p1p2_lo = iv_mul((p1_iv[0], p1_iv[0]), (p2[0], p2[0]))[0]
    p1p2_32_lo = iv_mul((p1p2_lo, p1p2_lo), iv_sqrt((p1p2_lo, p1p2_lo)))[0]
    s_32_hi = iv_mul(s, iv_sqrt(s))[1]
    rad_lo = iv_add((ONE, ONE), iv_add(iv_sqr(p1_iv), iv_scale_int(p1p2, 2)))[0]
    Tr_hi = iv_div(iv_mul(PI, (0, s_32_hi)), iv_mul((p1p2_32_lo, p1p2_32_lo), iv_mul(SQRT2, iv_sqrt((rad_lo, rad_lo)))))[1]

    dphi_A_hi = iv_div(iv_mul(iv_scale_int(iv_mul(SQRT2, PI), 2), L), iv_sqrt(neg_psi0))[1]
    gap_lo = PI[0] - dphi_A_hi
    if L[1] > 0:
        f1 = iv_mul(p1_iv, iv_sqr(iv_sub((ONE, ONE), iv_sqr(p1_iv))))
        f2 = iv_mul(p2, iv_sqr(iv_sub((ONE, ONE), iv_sqr(p2))))
        fmin_lo = min(f1[0], f2[0])
        if fmin_lo > 0:
            c_star_lo = iv_div(iv_scale_int((fmin_lo, fmin_lo), 3), iv_sqr((L[1], L[1])))[0]
            fac_lo = iv_sub((ONE, ONE), iv_div((ONE, ONE), iv_sqrt(iv_add((ONE, ONE), (c_star_lo, c_star_lo)))))[0]
            gap_B = iv_mul(TWO_PI, (fac_lo, fac_lo))[0]
            if gap_B > gap_lo:
                gap_lo = gap_B

    aL_Tr_hi = iv_mul(aL, (0, Tr_hi))[1]
    if gap_lo > 0 and aL_Tr_hi <= gap_lo:
        return 0

    mu_hi = iv_div(aL, lam_iv)[1]
    if gap_lo > 0:
        mu_B = iv_div((0, aL_Tr_hi), (gap_lo, gap_lo))[1]
        if mu_B < mu_hi:
            mu_hi = mu_B

    Q_hi = iv_div((0, qn_hi), s)[1]
    Fp_hi = iv_mul(
        FP_PREF,
        iv_mul(
            iv_sqrt((0, Q_hi)),
            iv_add(iv_scale_int(a_iv, 3), iv_scale_int(iv_mul((0, max(0, ONE - a_iv[0])), iv_sqr((0, Q_hi))), 16)),
        ),
    )[1]
    two_p1p2_p1 = iv_add(iv_scale_int(p1p2, 2), (ONE, ONE))
    p2_m_p1_hi = max(0, p2[1] - p1_iv[0])
    J_num_hi = iv_mul(
        iv_scale_int(y_iv, 2),
        iv_mul(
            (0, p2_m_p1_hi),
            iv_mul(iv_add(iv_sqr(p1_iv), two_p1p2_p1), iv_add(iv_sqr(p2), two_p1p2_p1)),
        ),
    )[1]
    J_y_hi = iv_div((0, J_num_hi), iv_mul(iv_sqr(s), s))[1]
    p1_m_p0_lo = iv_add(p1_iv, neg_psi0)[0]
    Tr_avg_hi = iv_div(iv_mul(iv_mul(SQRT2, PI), (0, M_phi_hi)), iv_sqrt((p1_m_p0_lo, p1_m_p0_lo)))[1]
    return iv_mul(THREE_PI_OVER_2, iv_mul((0, Fp_hi), iv_mul((0, J_y_hi), iv_mul((0, Tr_avg_hi), (0, mu_hi)))))[1]


def analytic_S1_strip_ub(delta1_iv, a_iv, lam_iv, M_phi_hi):
    """Analytic upper bound on integral of |W_-| over S1 = {0 < psi1 <= delta1, Q > 0}."""
    d1 = delta1_iv
    one_m_d1sq = iv_sub((ONE, ONE), iv_sqr(d1))
    c_width = iv_div(iv_int(2), iv_mul(a_iv, one_m_d1sq))
    psi2_min = iv_sqrt(iv_sub((ONE, ONE), iv_mul(c_width, d1)))
    assert psi2_min[0] > d1[1]
    c_L = iv_sqrt(iv_div(iv_int(4), iv_mul(a_iv, psi2_min)))
    q_max = iv_scale_int(d1, 2)
    brack_hi = iv_add(iv_scale_int(a_iv, 3), iv_scale_int(iv_mul((0, max(0, ONE - a_iv[0])), iv_sqr(q_max)), 16))[1]
    c_Fp = iv_mul(FP_PREF, iv_mul(SQRT2, (0, brack_hi)))
    p1_max_term = iv_add((ONE, ONE), iv_add(iv_scale_int(d1, 2), iv_sqr(d1)))
    p2_max_term = iv_add(iv_int(2), iv_scale_int(d1, 2))
    J_hi = iv_div(iv_mul(p1_max_term, p2_max_term), iv_mul(iv_sqr(psi2_min), psi2_min))[1]
    neg_p0_lo = iv_div((ONE, ONE), iv_add((ONE, ONE), d1))[0]
    Tr_avg_hi = iv_div(iv_mul(iv_mul(SQRT2, PI), (0, M_phi_hi)), iv_sqrt((neg_p0_lo, neg_p0_lo)))[1]
    d1_3_over_3 = iv_div(iv_mul(iv_sqr(d1), d1), iv_int(3))
    res = iv_mul(THREE_PI_OVER_2, c_Fp)
    res = iv_mul(res, (0, J_hi))
    res = iv_mul(res, (0, Tr_avg_hi))
    res = iv_mul(res, iv_div(iv_mul(a_iv, c_L), lam_iv))
    res = iv_mul(res, c_width)
    res = iv_mul(res, d1_3_over_3)
    return res[1]


# =============================================================================
# 4. Action-Angle Integrand (Point + Jet2) and Parallel Adaptive Engine
# =============================================================================
def eval_pt(p1_iv, u_iv, region, include_k0_pars, n_k2, a_iv, lam2_iv, b_list, panels):
    y_iv, y2, p2, p2_m_p1, s, jac_u, Q, sqrt_Q = geom_point(p1_iv, u_iv, a_iv, region)
    one_m_p1 = iv_sub((ONE, ONE), p1_iv)
    one_p_p1 = iv_add((ONE, ONE), p1_iv)
    one_p_p2 = iv_add((ONE, ONE), p2)
    p1p2 = iv_mul(p1_iv, p2)
    psi0 = iv_neg(iv_div(iv_add((ONE, ONE), p1p2), s))
    one_m_psi0 = iv_div(iv_mul(one_p_p1, one_p_p2), s)
    sqrt_1m0 = iv_sqrt(one_m_psi0)
    L = iv_mul(y_iv, iv_sqrt(iv_scale_int(iv_mul(one_m_psi0, one_m_p1), 2)))
    y_sq1mp1 = iv_mul(y_iv, iv_sqrt(one_m_p1))

    Fp = iv_mul(FP_PREF, iv_mul(sqrt_Q, iv_add(iv_scale_int(a_iv, 3), iv_scale_int(iv_mul(iv_sub((ONE, ONE), a_iv), iv_sqr(Q)), 16))))
    two_p1p2_p1 = iv_add(iv_scale_int(p1p2, 2), (ONE, ONE))
    J_tot = iv_mul(iv_div(iv_mul(iv_scale_int(y_iv, 2), iv_mul(p2_m_p1, iv_mul(iv_add(iv_sqr(p1_iv), two_p1p2_p1), iv_add(iv_sqr(p2), two_p1p2_p1)))), iv_mul(iv_sqr(s), s)), jac_u)

    c_4m3p0 = iv_sub(iv_int(4), iv_scale_int(psi0, 3))
    c_3mp0 = iv_sub(iv_int(3), psi0)
    two_sqrt_1m0 = iv_scale_int(sqrt_1m0, 2)
    j1 = j_const((ONE, ONE))
    j_psi0 = j_const(psi0)
    j_4m3p0 = j_const(c_4m3p0)
    j_2sq1m0 = j_const(two_sqrt_1m0)

    def rates_iv(sh, ch):
        sh2 = iv_sqr(sh); ch2 = iv_sqr(ch)
        psi = iv_add(iv_mul(p1_iv, sh2), iv_mul(p2, ch2))
        sq_pm0 = iv_sqrt(iv_sub(psi, psi0))
        d_sq = iv_mul(SQRT2, sq_pm0)
        dt = iv_div((ONE, ONE), iv_mul(iv_sqr(psi), d_sq))
        op = iv_add((ONE, ONE), psi)
        num_r = iv_add(iv_add(c_4m3p0, iv_mul(c_3mp0, psi)), iv_sqr(psi))
        den_r = iv_mul(op, iv_mul(iv_mul(d_sq, sqrt_1m0), iv_add(two_sqrt_1m0, iv_mul(op, sq_pm0))))
        return psi, d_sq, dt, iv_mul((HALF, HALF), iv_div(num_r, den_r))

    t_acc = (0, 0); pr_acc = (0, 0)
    pan_data = []
    for pan in panels:
        h = pan["h"]
        h3_12 = iv_mul(iv_mul(iv_sqr(h), h), INV12)
        h3_96 = iv_mul(iv_mul(iv_sqr(h), h), INV96)
        half_h = iv_mul(h, (HALF, HALF))
        psi_m, dsq_m, dt_m, pr_m = rates_iv(pan["sm_h"], pan["cm_h"])
        _, _, dt_q, pr_q = rates_iv(pan["sq_h"], pan["cq_h"])
        sh2_j = pan["sh2_j"]; ch2_j = pan["ch2_j"]
        psi_j = j_add(j_scale_iv(sh2_j, p1_iv), j_scale_iv(ch2_j, p2))
        sq_pm0_j = j_sqrt(j_sub(psi_j, j_psi0))
        d_sq_j = j_scale_iv(sq_pm0_j, SQRT2)
        dt_j = j_div(j1, j_mul(j_sqr(psi_j), d_sq_j))
        op_j = j_add(j1, psi_j)
        num_r_j = j_add(j_add(j_4m3p0, j_scale_iv(psi_j, c_3mp0)), j_sqr(psi_j))
        den_r_j = j_mul(op_j, j_mul(j_scale_iv(d_sq_j, sqrt_1m0), j_add(j_2sq1m0, j_mul(op_j, sq_pm0_j))))
        pr_j = j_scale_iv(j_div(num_r_j, den_r_j), (HALF, HALF))

        dt_s2 = iv_add(iv_mul(h, dt_m), iv_mul(h3_12, dt_j[2]))
        dt_s0 = iv_mul(h, dt_j[0])
        dt_step = (max(dt_s2[0], dt_s0[0]), min(dt_s2[1], dt_s0[1]))
        pr_s2 = iv_add(iv_mul(h, pr_m), iv_mul(h3_12, pr_j[2]))
        pr_s0 = iv_mul(h, pr_j[0])
        pr_step = (max(pr_s2[0], pr_s0[0]), min(pr_s2[1], pr_s0[1]))
        dt_h2 = iv_add(iv_mul(half_h, dt_q), iv_mul(h3_96, dt_j[2]))
        dt_h0 = iv_mul(half_h, dt_j[0])
        dt_half = (max(dt_h2[0], dt_h0[0]), min(dt_h2[1], dt_h0[1]))
        pr_h2 = iv_add(iv_mul(half_h, pr_q), iv_mul(h3_96, pr_j[2]))
        pr_h0 = iv_mul(half_h, pr_j[0])
        pr_half = (max(pr_h2[0], pr_h0[0]), min(pr_h2[1], pr_h0[1]))
        t_a = t_acc; pr_a = pr_acc
        t_m = iv_add(t_a, dt_half); pr_m_c = iv_add(pr_a, pr_half)
        t_b = iv_add(t_a, dt_step); pr_b = iv_add(pr_a, pr_step)
        t_acc = t_b; pr_acc = pr_b
        pan_data.append((pan, h, h3_12, psi_m, dsq_m, t_m, pr_m_c, (t_a[0], t_b[1]), (pr_a[0], pr_b[1]), sh2_j, ch2_j, psi_j, op_j, d_sq_j, dt_j, pr_j))

    Tr = iv_scale_int(t_acc, 2)
    Om_r = iv_div(TWO_PI, Tr)
    D_over_L = iv_scale_int(pr_acc, 2)
    ratio_pr_t = iv_div(pr_acc, t_acc)
    two_L = iv_scale_int(L, 2)

    H00 = (0, 0)
    Iphi2 = (0, 0)
    H2 = {n: (0, 0) for n in n_k2}

    for pan, h, h3_12, psi_m, dsq_m, t_m, pr_m_c, t_pan, pr_pan, sh2_j, ch2_j, psi_j, op_j, d_sq_j, dt_j, pr_j in pan_data:
        wr_m = iv_mul(Om_r, t_m)
        alpha_m = iv_mul(two_L, iv_sub(pr_m_c, iv_mul(ratio_pr_t, t_m)))
        t_j = (t_pan, dt_j[0], iv_mul(dt_j[1], (HALF, HALF)))
        pr_j_int = (pr_pan, pr_j[0], iv_mul(pr_j[1], (HALF, HALF)))
        wr_j = j_scale_iv(t_j, Om_r)
        alpha_j = j_scale_iv(j_sub(pr_j_int, j_scale_iv(t_j, ratio_pr_t)), two_L)

        Q_m = eval_Q_iv(psi_m, b_list)
        Q_j = eval_Q_jet(psi_j, b_list)
        if include_k0_pars:
            psi_m2 = iv_sqr(psi_m)
            om_m = iv_sub((ONE, ONE), psi_m2)
            pdt_m = iv_div(iv_mul(om_m, Q_m), dsq_m)
            p2dt_m = iv_mul(pdt_m, iv_mul(om_m, iv_mul(psi_m2, Q_m)))
            psi_j2 = j_sqr(psi_j)
            om_j = j_sub(j1, psi_j2)
            pdt_j = j_div(j_mul(om_j, Q_j), d_sq_j)
            p2dt_j = j_mul(pdt_j, j_mul(om_j, j_mul(psi_j2, Q_j)))
            H00 = iv_add(H00, iv_add(iv_mul(h, pdt_m), iv_mul(h3_12, pdt_j[2])))
            Iphi2 = iv_add(Iphi2, iv_add(iv_mul(h, p2dt_m), iv_mul(h3_12, p2dt_j[2])))

        if n_k2:
            P1p_dt_m = iv_div(iv_mul(iv_add((ONE, ONE), psi_m), Q_m), dsq_m)
            P1p_dt_j = j_div(j_mul(op_j, Q_j), d_sq_j)
            C_sing_m = iv_sub(iv_mul(y2, iv_sqr(pan["cm_h"])), iv_mul(one_m_p1, iv_sqr(pan["sm_h"])))
            S_sing_m = iv_mul(y_sq1mp1, pan["sm"])
            C_sing_j = j_sub(j_scale_iv(ch2_j, y2), j_scale_iv(sh2_j, one_m_p1))
            S_sing_j = j_scale_iv(pan["sth_j"], y_sq1mp1)
            A_m = iv_mul(P1p_dt_m, C_sing_m); B_m = iv_mul(P1p_dt_m, S_sing_m)
            A_j = j_mul(P1p_dt_j, C_sing_j); B_j = j_mul(P1p_dt_j, S_sing_j)
            for n in n_k2:
                k = n + 1
                if k == 0:
                    ang_m = alpha_m; ang_j = alpha_j
                else:
                    ang_m = iv_sub(alpha_m, iv_scale_int(wr_m, k))
                    ang_j = j_sub(alpha_j, j_scale_int(wr_j, k))
                sm, cm = iv_sin_cos(ang_m)
                sj, cj = j_sin_cos(ang_j)
                H2[n] = iv_add(H2[n], iv_add(iv_mul(h, iv_sub(iv_mul(A_m, cm), iv_mul(B_m, sm))),
                                             iv_mul(h3_12, j_sub(j_mul(A_j, cj), j_mul(B_j, sj))[2])))

    inv_Tr = iv_div((ONE, ONE), Tr)
    two_a_L = iv_scale_int(iv_mul(a_iv, L), 2)
    two_L_D = iv_scale_int(iv_mul(L, D_over_L), 2)
    lam2_Tr2 = iv_mul(lam2_iv, iv_sqr(Tr))

    s0 = (0, 0)
    if include_k0_pars:
        den0 = iv_add((ONE, ONE), iv_div(lam2_Tr2, TWO_PI_SQ))
        s0 = iv_div(iv_sub(iv_mul((HALF, HALF), Iphi2), iv_mul(inv_Tr, iv_sqr(H00))), den0)

    s2 = (0, 0)
    for n in n_k2:
        if n == -1:
            om_term = iv_div(a_iv, D_over_L)
            gam_n = two_L_D
        else:
            gam_n = iv_add(iv_scale_int(TWO_PI, n + 1), two_L_D)
            om_term = iv_div(two_a_L, gam_n)
        den = iv_add((ONE, ONE), iv_div(lam2_Tr2, iv_sqr(gam_n)))
        eff = iv_div(iv_scale_int(iv_add(inv_Tr, om_term), 3), den)
        s2 = iv_add(s2, iv_mul(eff, iv_sqr(H2[n])))

    return iv_mul(iv_mul(TWO_PI, iv_mul(Fp, J_tot)), iv_add(s0, s2))


def eval_jet(p1_iv, u_iv, region, include_k0_pars, n_k2_pos, n_k2_neg, diff_var, a_iv, lam2_iv, b_list, panels, tail_cap=None):
    p1_j = j_var(p1_iv) if diff_var == "p1" else j_const(p1_iv)
    u_j = j_var(u_iv) if diff_var == "u" else j_const(u_iv)
    j1 = j_const((ONE, ONE))
    a_j = j_const(a_iv)
    lam2_j = j_const(lam2_iv)

    y_j, y2_j, p2_j, p2_m_p1_j, s_j, jac_u_j, Q_j, sqrt_Q_j = geom_jet(p1_j, u_j, a_j, region)
    one_m_p1_j = j_sub(j1, p1_j)
    one_p_p1_j = j_add(j1, p1_j)
    one_p_p2_j = j_add(j1, p2_j)
    p1p2_j = j_mul(p1_j, p2_j)
    psi0_j = j_scale_int(j_div(j_add(j1, p1p2_j), s_j), -1)
    one_m_psi0_j = j_div(j_mul(one_p_p1_j, one_p_p2_j), s_j)
    sqrt_1m0_j = j_sqrt(one_m_psi0_j)
    L_j = j_mul(y_j, j_sqrt(j_scale_int(j_mul(one_m_psi0_j, one_m_p1_j), 2)))
    y_sq1mp1_j = j_mul(y_j, j_sqrt(one_m_p1_j))

    Fp_j = j_scale_iv(j_mul(sqrt_Q_j, j_add(j_scale_int(a_j, 3), j_scale_int(j_mul(j_sub(j1, a_j), j_sqr(Q_j)), 16))), FP_PREF)
    two_p1p2_p1_j = j_add(j_scale_int(p1p2_j, 2), j1)
    J_tot_j = j_mul(j_div(j_mul(j_scale_int(y_j, 2), j_mul(p2_m_p1_j, j_mul(j_add(j_sqr(p1_j), two_p1p2_p1_j), j_add(j_sqr(p2_j), two_p1p2_p1_j)))), j_mul(j_sqr(s_j), s_j)), jac_u_j)

    c_4m3p0_j = j_sub(j_const(iv_int(4)), j_scale_int(psi0_j, 3))
    c_3mp0_j = j_sub(j_const(iv_int(3)), psi0_j)
    two_sqrt_1m0_j = j_scale_int(sqrt_1m0_j, 2)

    t_acc = j_const((0, 0)); pr_acc = j_const((0, 0))
    pan_jets = []
    for pan in panels:
        h = pan["h"]; h_0toh = (0, h[1])
        sh2 = iv_sqr(pan["sp_h"]); ch2 = iv_sqr(pan["cp_h"])
        psi_j = j_add(j_scale_iv(p1_j, sh2), j_scale_iv(p2_j, ch2))
        sq_pm0_j = j_sqrt(j_sub(psi_j, psi0_j))
        d_sq_j = j_scale_iv(sq_pm0_j, SQRT2)
        dt_j = j_div(j1, j_mul(j_sqr(psi_j), d_sq_j))
        op_j = j_add(j1, psi_j)
        num_r_j = j_add(j_add(c_4m3p0_j, j_mul(c_3mp0_j, psi_j)), j_sqr(psi_j))
        den_r_j = j_mul(op_j, j_mul(j_mul(d_sq_j, sqrt_1m0_j), j_add(two_sqrt_1m0_j, j_mul(op_j, sq_pm0_j))))
        pr_j = j_scale_iv(j_div(num_r_j, den_r_j), (HALF, HALF))
        t_pan_j = j_add(t_acc, j_scale_iv(dt_j, h_0toh))
        pr_pan_j = j_add(pr_acc, j_scale_iv(pr_j, h_0toh))
        t_acc = j_add(t_acc, j_scale_iv(dt_j, h))
        pr_acc = j_add(pr_acc, j_scale_iv(pr_j, h))
        pan_jets.append((pan, h, sh2, ch2, psi_j, op_j, d_sq_j, t_pan_j, pr_pan_j))

    Tr_j = j_scale_int(t_acc, 2)
    Om_r_j = j_div(j_const(TWO_PI), Tr_j)
    D_over_L_j = j_scale_int(pr_acc, 2)
    ratio_j = j_div(pr_acc, t_acc)
    two_L_j = j_scale_int(L_j, 2)
    two_a_L_j = j_scale_int(j_mul(a_j, L_j), 2)
    two_L_D_j = j_scale_int(j_mul(L_j, D_over_L_j), 2)

    dphi_m_pi_hi = iv_mul(L_j[0], D_over_L_j[0])[1]
    gap_lo = max(0, PI[0] - dphi_m_pi_hi)
    two_aL_Tr_hi = iv_mul(two_a_L_j[0], Tr_j[0])[1]

    act_neg = []
    for n in n_k2_neg:
        k_abs = -n
        abs_gam_lo = iv_add(iv_scale_int(TWO_PI, k_abs - 2), iv_scale_int((gap_lo, gap_lo), 2))[0]
        if two_aL_Tr_hi > abs_gam_lo:
            act_neg.append(n)
    n_k2 = list(n_k2_pos) + act_neg

    H00_j = j_const((0, 0))
    Iphi2_j = j_const((0, 0))
    H2 = {n: j_const((0, 0)) for n in n_k2}
    phi2_dt_int = (0, 0)
    need_tail = (tail_cap is not None)

    for pan, h, sh2, ch2, psi_j, op_j, d_sq_j, t_pan_j, pr_pan_j in pan_jets:
        wr_j = j_mul(Om_r_j, t_pan_j)
        alpha_j = j_mul(two_L_j, j_sub(pr_pan_j, j_mul(ratio_j, t_pan_j)))
        Q_pj = eval_Q_jet(psi_j, b_list)
        if include_k0_pars:
            psi_j2 = j_sqr(psi_j)
            om_j = j_sub(j1, psi_j2)
            pdt_j = j_div(j_mul(om_j, Q_pj), d_sq_j)
            p2dt_j = j_mul(pdt_j, j_mul(om_j, j_mul(psi_j2, Q_pj)))
            H00_j = j_add(H00_j, j_scale_iv(pdt_j, h))
            Iphi2_j = j_add(Iphi2_j, j_scale_iv(p2dt_j, h))
            if need_tail:
                phi2_dt_int = iv_add(phi2_dt_int, iv_mul(h, p2dt_j[0]))
        elif need_tail:
            psi0_i = psi_j[0]
            phi2_dt = iv_div(iv_mul(iv_sqr(iv_sub((ONE, ONE), iv_sqr(psi0_i))), iv_mul(iv_sqr(psi0_i), iv_sqr(Q_pj[0]))), d_sq_j[0])
            phi2_dt_int = iv_add(phi2_dt_int, iv_mul(h, phi2_dt))
        if n_k2:
            P1p_dt_j = j_div(j_mul(op_j, Q_pj), d_sq_j)
            C_sing_j = j_sub(j_scale_iv(y2_j, ch2), j_scale_iv(one_m_p1_j, sh2))
            S_sing_j = j_scale_iv(y_sq1mp1_j, pan["sp"])
            A_j = j_mul(P1p_dt_j, C_sing_j); B_j = j_mul(P1p_dt_j, S_sing_j)
            for n in n_k2:
                k = n + 1
                ang_j = alpha_j if k == 0 else j_sub(alpha_j, j_scale_int(wr_j, k))
                sj, cj = j_sin_cos(ang_j)
                H2[n] = j_add(H2[n], j_scale_iv(j_sub(j_mul(A_j, cj), j_mul(B_j, sj)), h))

    inv_Tr_j = j_div(j1, Tr_j)
    lam2_Tr2_j = j_mul(lam2_j, j_sqr(Tr_j))

    s0_j = j_const((0, 0))
    if include_k0_pars:
        den0_j = j_add(j1, j_div(lam2_Tr2_j, j_const(TWO_PI_SQ)))
        s0_j = j_div(j_sub(j_scale_iv(Iphi2_j, (HALF, HALF)), j_mul(inv_Tr_j, j_sqr(H00_j))), den0_j)

    s2_j = j_const((0, 0))
    for n in n_k2:
        if n == -1:
            om_term_j = j_div(a_j, D_over_L_j)
            gam_j = two_L_D_j
        else:
            gam_j = j_add(j_const(iv_scale_int(TWO_PI, n + 1)), two_L_D_j)
            assert gam_j[0][0] > 0 or gam_j[0][1] < 0
            om_term_j = j_div(two_a_L_j, gam_j)
        den_j = j_add(j1, j_div(lam2_Tr2_j, j_sqr(gam_j)))
        eff_j = j_div(j_scale_int(j_add(inv_Tr_j, om_term_j), 3), den_j)
        s2_j = j_add(s2_j, j_mul(eff_j, j_sqr(H2[n])))

    W_j = j_mul(j_scale_iv(j_mul(Fp_j, J_tot_j), TWO_PI), j_add(s0_j, s2_j))

    tail_hi = 0
    if need_tail:
        # Exact Parseval tail over all n <= -(tail_cap + 1):
        # 2*pi * (3/4) * Tr * mult * (2/Tr * phi2_dt_int) = 3*pi * mult * phi2_dt_int
        abs_gam_tail = iv_add(iv_scale_int(TWO_PI, tail_cap - 1), iv_scale_int((gap_lo, gap_lo), 2))[0]
        if two_aL_Tr_hi > abs_gam_tail:
            m1 = iv_div((0, two_aL_Tr_hi), (abs_gam_tail, abs_gam_tail))[1] - ONE
            aL_Tr_hi = iv_mul(iv_mul(a_iv, L_j[0]), Tr_j[0])[1]
            aL_Tr_sq = ((aL_Tr_hi * aL_Tr_hi) + MASK) >> BITS
            den_lo = lam2_Tr2_j[0][0] + ((abs_gam_tail * abs_gam_tail) >> BITS)
            m2 = -((-(aL_Tr_sq << BITS)) // den_lo)
            mult = m1 if m1 < m2 else m2
            if mult > 0:
                tail_hi = iv_mul(THREE_PI, iv_mul((0, Fp_j[0][1]), iv_mul((0, J_tot_j[0][1]), iv_mul((0, phi2_dt_int[1]), (0, mult)))))[1]
    return W_j, n_k2, tail_hi


def _worker(args):
    p1_a, p1_b, u_a, u_b, region, inc_k0, n_pos, n_neg, nonneg, tail_cap, a_iv, lam2_iv, b_list, box_tol, max_depth, nth_pt, nth_bx, k_comp = args
    panels_pt = make_theta_panels(nth_pt, False)
    panels_bx = make_theta_panels(nth_bx, False)
    panels_pt_cl = make_theta_panels(nth_pt + 12, True)
    panels_bx_cl = make_theta_panels(nth_bx + 12, True)
    tot_lo = 0; tot_hi = 0; tot_tail = 0; n_sub = 0; hit_maxd = 0
    inv_k2 = iv_frac(1, k_comp * k_comp)
    inv_12k2 = iv_frac(1, 12 * k_comp * k_comp)

    def rec(pa, pb, ua, ub, depth):
        nonlocal tot_lo, tot_hi, tot_tail, n_sub, hit_maxd
        p1_box = (pa, pb); u_box = (ua, ub)
        h1 = (pb - pa, pb - pa); hu = (ub - ua, ub - ua)
        area = iv_mul(h1, hu)
        use_cl = (pa < (ONE // 4))
        ppt = panels_pt_cl if use_cl else panels_pt
        pbx = panels_bx_cl if use_cl else panels_bx

        w_j2, act_k2, tail_hi = eval_jet(p1_box, u_box, region, inc_k0, n_pos, n_neg, "u", a_iv, lam2_iv, b_list, pbx, tail_cap=tail_cap)
        if not inc_k0 and not act_k2:
            n_sub += 1
            return

        if k_comp == 1:
            p1_m = ((pa + pb) >> 1, (pa + pb + 1) >> 1)
            u_m = ((ua + ub) >> 1, (ua + ub + 1) >> 1)
            w_j1, _, _ = eval_jet(p1_box, u_m, region, inc_k0, act_k2, [], "p1", a_iv, lam2_iv, b_list, pbx, tail_cap=None)
            w_pt = eval_pt(p1_m, u_m, region, inc_k0, act_k2, a_iv, lam2_iv, b_list, ppt)
            e_pt = iv_mul(area, w_pt)
            h1_3_12 = iv_mul(iv_mul(iv_sqr(h1), h1), INV12)
            hu_3_12 = iv_mul(iv_mul(iv_sqr(hu), hu), INV12)
            e_11 = iv_mul(iv_mul(h1_3_12, hu), w_j1[2])
            e_22 = iv_mul(iv_mul(h1, hu_3_12), w_j2[2])
        else:
            w_j1, _, _ = eval_jet(p1_box, u_box, region, inc_k0, act_k2, [], "p1", a_iv, lam2_iv, b_list, pbx, tail_cap=None)
            sum_pt = (0, 0)
            dp = pb - pa; du = ub - ua
            for i in range(k_comp):
                pm = pa + ((2 * i + 1) * dp) // (2 * k_comp)
                p1_pt = (pm, pm + 1)
                for j in range(k_comp):
                    um = ua + ((2 * j + 1) * du) // (2 * k_comp)
                    u_pt = (um, um + 1)
                    sum_pt = iv_add(sum_pt, eval_pt(p1_pt, u_pt, region, inc_k0, act_k2, a_iv, lam2_iv, b_list, ppt))
            e_pt = iv_mul(iv_mul(area, inv_k2), sum_pt)
            e_11 = iv_mul(iv_mul(iv_mul(iv_sqr(h1), h1), inv_12k2), iv_mul(hu, w_j1[2]))
            e_22 = iv_mul(iv_mul(iv_mul(iv_sqr(hu), hu), inv_12k2), iv_mul(h1, w_j2[2]))

        box_iv = iv_add(e_pt, iv_add(e_11, e_22))
        box_0 = iv_mul(area, w_j2[0])
        lo = max(box_iv[0], box_0[0])
        hi = min(box_iv[1], box_0[1])
        if nonneg and lo < 0:
            lo = 0
        assert lo <= hi
        tail_box = iv_mul(area, (0, tail_hi))[1]

        if (hi - lo) > box_tol and depth < max_depth:
            w11 = e_11[1] - e_11[0]; w22 = e_22[1] - e_22[0]
            if w11 >= w22:
                pm = (pa + pb) >> 1
                rec(pa, pm, ua, ub, depth + 1); rec(pm, pb, ua, ub, depth + 1)
            else:
                um = (ua + ub) >> 1
                rec(pa, pb, ua, um, depth + 1); rec(pa, pb, um, ub, depth + 1)
            return
        if (hi - lo) > box_tol:
            hit_maxd += 1
        tot_lo += lo; tot_hi += hi; tot_tail += tail_box; n_sub += 1

    rec(p1_a, p1_b, u_a, u_b, 0)
    return (tot_lo, tot_hi, tot_tail, n_sub, hit_maxd)


# =============================================================================
# 5. Analytic Growth-Rate Upper Bound & Companion Real-Mode Stability Theorem
# =============================================================================
def certify_lambda_hi(ra_frac):
    """Exact 80-bit enclosure of the analytic upper bound lambda_hi(a):
      lambda_hi(a) = (a / 2) * sqrt(alpha * beta / (1 - alpha)),
      alpha = max(9, 15 - 6a) / 35,
      beta  = 6 * M_g(a) / 35,  M_g(a) = 3*s_* / ((1 + a*s_*)*sqrt(1 + s_*)),
      s_*   = (1 + sqrt(1 + 8a)) / (2a).
    """
    a_frac = Fraction(1) / (ra_frac * ra_frac)
    a_iv = iv_frac(a_frac.numerator, a_frac.denominator)
    c_w_frac = max(Fraction(9), Fraction(15) - 6 * a_frac)
    alpha_iv = iv_frac(c_w_frac.numerator, 35 * c_w_frac.denominator)
    s_star = iv_div(iv_add((ONE, ONE), iv_sqrt(iv_add((ONE, ONE), iv_scale_int(a_iv, 8)))), iv_scale_int(a_iv, 2))
    M_g = iv_div(iv_scale_int(s_star, 3), iv_mul(iv_add((ONE, ONE), iv_mul(a_iv, s_star)), iv_sqrt(iv_add((ONE, ONE), s_star))))
    beta_iv = iv_div(iv_scale_int(M_g, 6), iv_int(35))
    rad = iv_div(iv_mul(alpha_iv, beta_iv), iv_sub((ONE, ONE), alpha_iv))
    return iv_mul(iv_mul((HALF, HALF), a_iv), iv_sqrt(rad))


def certify_companion_real_l2_stability():
    """Verify the closed-form AM-GM inequality C(1/100) < 25/7 proving
    sup_{||Phi||=1} <Phi, M_2(lambda) Phi> < 1 for all r_a >= 10 and all real lambda > 0."""
    a = iv_frac(1, 100)
    sq_a = iv_sqrt(a)
    a_14 = iv_sqrt(sq_a)
    a_54 = iv_mul(a, a_14)
    sq2 = SQRT2
    sq3 = iv_sqrt(iv_int(3))
    c3_34 = iv_sqrt(iv_mul(iv_int(3), sq3))  # 3^{3/4}
    sq5 = iv_sqrt(iv_int(5))
    c5_54 = iv_mul(iv_int(5), iv_sqrt(sq5))  # 5^{5/4}
    # C(a) = 27*sqrt(2)*a + 24*sqrt(2/3)*sqrt(a)
    #      + (90*sqrt(2)*3^{3/4}/pi)*a^{5/4} + (72*sqrt(2)*256/(15*pi*5^{5/4}))*a
    t1 = iv_mul(iv_scale_int(sq2, 27), a)
    t2 = iv_mul(iv_scale_int(iv_div(sq2, sq3), 24), sq_a)
    t3 = iv_mul(iv_div(iv_scale_int(iv_mul(sq2, c3_34), 90), PI), a_54)
    t4 = iv_mul(iv_div(iv_scale_int(sq2, 72 * 256), iv_mul(iv_scale_int(PI, 15), c5_54)), a)
    C_iv = iv_add(iv_add(t1, t2), iv_add(t3, t4))
    budget = iv_frac(25, 7)
    assert C_iv[1] < budget[0], "Companion real-mode stability bound failed"
    return C_iv, budget


# =============================================================================
# 6. Master Certification Driver (Deterministic Output)
# =============================================================================
def run_self_tests(b_list):
    # 1. Machin pi enclosure
    pi_lo_ref = iv_frac(31415926535897932384, 10 ** 19)[0]
    pi_hi_ref = iv_frac(31415926535897932385, 10 ** 19)[1]
    assert PI[0] >= pi_lo_ref and PI[1] <= pi_hi_ref
    assert (PI[1] - PI[0]) < (ONE // (10 ** 20))
    # 2. Trig table consistency (1001 points)
    for k in range(-500, 501):
        x = (k * ONE) // 137
        s, c = iv_sin_cos_pt(x)
        sc = iv_add(iv_sqr(s), iv_sqr(c))
        assert sc[0] <= ONE <= sc[1]
        if -ONE <= x <= ONE:
            s2, c2 = _sin_cos_taylor26((x, x))
            assert max(s[0], s2[0]) <= min(s[1], s2[1])
            assert max(c[0], c2[0]) <= min(c[1], c2[1])
    # 3. Exact Region-A Q factorization (171 points)
    a_t = iv_frac(10000, 10609)
    for i in range(1, 20):
        p1 = iv_frac(i, 40)
        for j in range(1, 10):
            w = iv_frac(j, 10)
            y, _, _, _, s, _, Q, _ = geom_point(p1, w, a_t, "A")
            Q_dir = iv_div(qnum_pt(p1[0], y[0], a_t), s)
            assert max(Q[0], Q_dir[0]) <= min(Q[1], Q_dir[1]) + 1024
    # 4. Exact Hdot^1_2 norm squared of test polynomial
    coeffs = u_poly_to_monomial(b_list)
    q_rat, q_invpi, norm_iv = exact_H1_norm2_iv(coeffs)
    print("PART 1: ARITHMETIC AND IDENTITY SELF-TESTS")
    print(f"  Machin pi enclosure      : [{iv_fmt_lo(PI[0], 18)}, {iv_fmt_hi(PI[1], 18)}] (PASS)")
    print("  Trig table (1001 pts)    : sin^2+cos^2 contains 1, matches Taylor-26 (PASS)")
    print("  Region-A Q factorization : 171 points match direct formula (PASS)")
    print(f"  Test polynomial Q(psi)   : b = {b_list}")
    print(f"  Exact ||Phi||^2_Hdot1    : {q_rat} + ({q_invpi}) / pi")
    print(f"                           : [{iv_fmt_lo(norm_iv[0], 12)}, {iv_fmt_hi(norm_iv[1], 12)}]")
    return norm_iv


def certify_point(ra_frac, lam_frac, b_list, norm_iv, tA, tB, n_pos_B, n_neg_cap, d1_den, k_comp_A, workers):
    a_frac = Fraction(1) / (ra_frac * ra_frac)
    a_iv = iv_frac(a_frac.numerator, a_frac.denominator)
    lam_iv = iv_frac(lam_frac.numerator, lam_frac.denominator)
    lam2_iv = iv_sqr(lam_iv)
    M_phi_hi = compute_M_phi(b_list, n_sub=200)
    lam_hi_iv = certify_lambda_hi(ra_frac)

    def pstar_poly(p_v):
        p2 = iv_sqr((p_v, p_v))
        return iv_sub(iv_add(iv_mul(iv_sub((ONE, ONE), a_iv), iv_sqr(p2)), iv_mul(iv_add((ONE, ONE), iv_scale_int(a_iv, 2)), p2)), a_iv)
    lo_s, hi_s = 0, ONE
    for _ in range(42):
        mid_s = (lo_s + hi_s) >> 1
        if pstar_poly(mid_s)[1] < 0:
            lo_s = mid_s
        else:
            hi_s = mid_s
    p_A, p_B = lo_s, hi_s
    assert pstar_poly(p_A)[1] < 0 and pstar_poly(p_B)[0] > 0

    d1_pt = iv_frac(1, d1_den)[0]
    s1_ub = analytic_S1_strip_ub((d1_pt, d1_pt), a_iv, lam_iv, M_phi_hi)
    p_cap = iv_frac(96, 100)[0]
    y_cap_hi = iv_sqrt(iv_sub((ONE, ONE), (p_cap, p_cap)))[1]
    s2_ub = analytic_Wneg_box_ub((p_cap, ONE), (0, y_cap_hi), a_iv, lam_iv, M_phi_hi)
    assert s2_ub == 0
    y_star_hi = iv_sqrt(iv_sub((ONE, ONE), (p_A, p_A)))[1]
    s_star_ub = iv_mul((p_B - p_A, p_B - p_A), iv_mul((y_star_hi, y_star_hi), (0, analytic_Wneg_box_ub((p_A, p_B), (0, y_star_hi), a_iv, lam_iv, M_phi_hi))))[1]

    w_top = iv_frac(999, 1000)[0]
    v_bot_A_hi = iv_sub((ONE, ONE), iv_sqr((w_top, w_top)))[1]
    v_bot_B = iv_frac(2, 1000)[0]
    s3_ub = 0
    s3_edges_A = [d1_pt + ((p_A - d1_pt) * (k * k)) // 144 for k in range(13)]
    s3_edges_A[-1] = p_A
    for k in range(12):
        pa, pb = s3_edges_A[k], s3_edges_A[k + 1]
        ym_hi = geom_point((pb, pb), (0, 0), a_iv, "A")[0][1]
        yb_hi = iv_mul((0, v_bot_A_hi), (0, ym_hi))[1]
        ub = analytic_Wneg_box_ub((pa, pb), (0, yb_hi), a_iv, lam_iv, M_phi_hi)
        s3_ub += iv_mul((pb - pa, pb - pa), iv_mul((yb_hi, yb_hi), (0, ub)))[1]
    ym_B_hi = iv_sqrt(iv_sub((ONE, ONE), (p_B, p_B)))[1]
    yb_B_hi = iv_mul((v_bot_B, v_bot_B), (0, ym_B_hi))[1]
    ub_B = analytic_Wneg_box_ub((p_B, p_cap), (0, yb_B_hi), a_iv, lam_iv, M_phi_hi)
    s3_ub += iv_mul((p_cap - p_B, p_cap - p_B), iv_mul((yb_B_hi, yb_B_hi), (0, ub_B)))[1]

    def make_grid(nA1, nAw, nB1, nBv):
        # Strictly integer grid construction (zero floating-point dependence!)
        boxes = []
        pA = [d1_pt + ((p_A - d1_pt) * math.isqrt((i ** 3) * (10 ** 12) // (nA1 ** 3))) // (10 ** 6) for i in range(nA1 + 1)]
        pA[0] = d1_pt; pA[-1] = p_A
        wA = [(w_top * j) // nAw for j in range(nAw + 1)]
        wA[0] = 0; wA[-1] = w_top
        for i in range(nA1):
            for j in range(nAw):
                boxes.append((pA[i], pA[i + 1], wA[j], wA[j + 1], "A"))
        pB = [p_B + ((p_cap - p_B) * i) // nB1 for i in range(nB1 + 1)]
        pB[0] = p_B; pB[-1] = p_cap
        vB = [v_bot_B + ((ONE - v_bot_B) * j) // nBv for j in range(nBv + 1)]
        vB[0] = v_bot_B; vB[-1] = ONE
        for i in range(nB1):
            for j in range(nBv):
                boxes.append((pB[i], pB[i + 1], vB[j], vB[j + 1], "B"))
        return boxes

    def run_pass(inc_k0, n_pos, n_neg, nonneg, tail_cap, grid, tol_frac, max_d, nth_pt, nth_bx, k_comp):
        bt = (norm_iv[0] * tol_frac.numerator) // tol_frac.denominator
        tasks = [(pa, pb, ua, ub, reg, inc_k0, n_pos, n_neg, nonneg, tail_cap, a_iv, lam2_iv, b_list, bt, max_d, nth_pt, nth_bx, k_comp)
                 for (pa, pb, ua, ub, reg) in grid]
        if workers > 1:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                res = list(ex.map(_worker, tasks, chunksize=4))
        else:
            res = [_worker(t) for t in tasks]
        lo = sum(r[0] for r in res)
        hi = sum(r[1] for r in res)
        tail = sum(r[2] for r in res)
        nb = sum(r[3] for r in res)
        hm = sum(r[4] for r in res)
        return lo, hi, tail, nb, hm

    loA, hiA, tailA, nbA, hmA = run_pass(
        True, [-1, 0, 1, 2], list(range(-n_neg_cap, -1)), False, n_neg_cap,
        make_grid(24, 16, 10, 10), tA, 8, 40, 36, k_comp_A,
    )
    loB = hiB = nbB = hmB = 0
    if tB is not None and n_pos_B:
        loB, hiB, _, nbB, hmB = run_pass(
            False, list(n_pos_B), [], True, None,
            make_grid(20, 14, 8, 8), tB, 8, 40, 44, 2,
        )

    tot_strip = s1_ub + s2_ub + s_star_ub + s3_ub
    final_lo = loA + loB - tailA - tot_strip
    rqA = iv_div((loA, hiA), norm_iv)
    rqB = iv_div((loB, hiB), norm_iv)
    rq_tail = iv_div((tailA, tailA), norm_iv)[1]
    rq_strip = iv_div((tot_strip, tot_strip), norm_iv)[1]
    rq_final = iv_div((final_lo, final_lo), norm_iv)[0]
    assert rq_final > ONE, f"Certification failed at r_a={ra_frac}: RQ_lo={iv_fmt_lo(rq_final, 7)}"

    print(f"  r_a = {ra_frac} ({float(ra_frac):.4f}), lam_0 = {lam_frac} ({float(lam_frac):.6f}):")
    print(f"    Pass A (k0_pars + k2:-1..2,-2..-{n_neg_cap:2d}): {nbA:5d} boxes ({hmA} cap) -> [{iv_fmt_lo(rqA[0], 7)}, {iv_fmt_hi(rqA[1], 7)}]")
    if tB is not None and n_pos_B:
        print(f"    Pass B (k2:{min(n_pos_B)}..{max(n_pos_B)})                 : {nbB:5d} boxes ({hmB} cap) -> [{iv_fmt_lo(rqB[0], 7)}, {iv_fmt_hi(rqB[1], 7)}]")
    print(f"    Parseval tail (n<=-{n_neg_cap+1:2d}) <= {iv_fmt_hi(rq_tail, 7)} | Strips (S1+S2+S*+S3+S4) <= {iv_fmt_hi(rq_strip, 7)}")
    print(f"    CERTIFIED RQ LOWER BOUND = {iv_fmt_lo(rq_final, 7)} > 1.0000000 (PASS)")
    print(f"    CERTIFIED GROWTH-RATE ENCLOSURE (ell=2): lambda_* in ({float(lam_frac):.6f}, {iv_fmt_hi(lam_hi_iv[1], 6)})")
    return rq_final, lam_hi_iv


def main():
    b5 = [1, 15, -8, -6, 24]
    workers = min(os.cpu_count() or 1, 64)
    print("=" * 78)
    print("PC-090440 RIGOROUS VERIFICATION SUITE (80-BIT EXACT INTEGER INTERVALS)")
    print("=" * 78)
    norm_iv = run_self_tests(b5)

    print("\nPART 2: ANALYTIC UPPER BOUNDS ON GROWTH RATES lambda_hi(r_a)")
    for ra_f in [Fraction(19, 20), Fraction(1, 1), Fraction(51, 50), Fraction(103, 100)]:
        lh = certify_lambda_hi(ra_f)
        print(f"  r_a = {str(ra_f):>7s} ({float(ra_f):.4f}) : lambda_hi in [{iv_fmt_lo(lh[0], 7)}, {iv_fmt_hi(lh[1], 7)}]")

    print("\nPART 3: COMPANION THEOREM (NO PURELY REAL ell=2 GROWING MODES FOR r_a >= 10)")
    C_iv, budget = certify_companion_real_l2_stability()
    print(f"  C(a = 1/100) in [{iv_fmt_lo(C_iv[0], 7)}, {iv_fmt_hi(C_iv[1], 7)}] < 25/7 = {iv_fmt_lo(budget[0], 7)}... (PASS)")

    print("\nPART 4: ZERO-GAP RIGOROUS CERTIFICATION OF EXPONENTIALLY GROWING ell=2 MODES")
    cases = [
        (Fraction(19, 20),  Fraction(5, 1000),  Fraction(2, 100000), None,             (),        10, 1000, 1),
        (Fraction(1, 1),    Fraction(2, 1000),  Fraction(8, 1000000), None,            (),        10, 1000, 1),
        (Fraction(51, 50),  Fraction(1, 1000),  Fraction(3, 1000000), None,            (),        12, 1200, 2),
        (Fraction(103, 100), Fraction(1, 10000), Fraction(8, 10000000), Fraction(8, 10000000), (3, 4, 5), 14, 1500, 2),
    ]
    for ra_f, lam_f, tA, tB, nB, ncap, d1d, kcA in cases:
        certify_point(ra_f, lam_f, b5, norm_iv, tA, tB, nB, ncap, d1d, kcA, workers)

    print("\n" + "=" * 78)
    print("ALL CHECKS PASSED. CERTIFIED R_inst = 103/100 = 1.03 (ell = 2, Re(lambda) > 0).")
    print("=" * 78)


if __name__ == "__main__":
    main()
