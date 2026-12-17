#!/usr/bin/env python3
"""
Standalone zero-float pure-rational verifier for the Metric TSP subtour-LP
integrality-gap upper bound (Tao C_75a):

    C_75a <= 3/2 - 5.068961 * 10^-18   (exact rational saving > 5068961 / 10^24).

Improves on [Tir2026-75a] (3/2 - 4.907837 * 10^-18) by +1.61124e-19 (+3.283%)
and on PR #1079 (3/2 - 4.9959441 * 10^-18) by +7.3017e-20 (+1.462%) using:
  - 11 verbatim parameter rows from [Son2026] Definition 4.2 with d_0 = 2e-8
    unchanged (rows 1, 5, 12, 17, 18, 21, 22, 26, 27, 31, 32),
  - pointwise threshold-adaptive pairwise convex mixtures w = lam*w_1 + (1-lam)*w_2
    on the common near-min-cut hierarchy at each threshold t in (0, H],
  - exact capacity-reservation constraint f*u_star + z_0 <= V_star*f in Section 4,
  - exact n >= 4 horizontal bundle rate a_4 = p*(1 - gamma*(1 + alpha)) in
    Cases 1 and 2 of Section 5 (keeping a on upward good top edges and Case 3),
  - exact piecewise-rational integration over 100 contiguous subintervals of [0, H].

Verification architecture:
  - 100% exact Python fractions.Fraction arithmetic (zero floats, zero math
    imports, pure stdlib Python).
  - Checks every algebraic inequality of [Gu2026] Sections 2-7 for every row
    and subinterval in schedule_witness.json.
  - Runs 7 planted-error negative controls (all strictly refused).
"""
from __future__ import annotations

import copy
import json
import platform
import time
from fractions import Fraction
from pathlib import Path


WITNESS_PATH = Path(__file__).resolve().parent / "schedule_witness.json"
TARGET_SAVING = Fraction(5068961, 10**24)


def fmt_dec(val: Fraction, digits: int = 24) -> str:
    neg = val < 0
    if neg:
        val = -val
    p10 = 10**digits
    scaled = (val.numerator * p10) // val.denominator
    s = f"{scaled // p10}.{scaled % p10:0{digits}d}"
    return "-" + s if neg else s


def eval_row_bound(
    row: dict[str, str],
    d0: Fraction,
    t_hi: Fraction,
    u_star: Fraction,
    z0: Fraction,
) -> tuple[Fraction, Fraction, Fraction]:
    one = Fraction(1, 1)
    two = Fraction(2, 1)

    h = Fraction(row["h"])
    r0 = Fraction(row["r0"])
    q = Fraction(row["q"])
    p = Fraction(row["p"])
    s = Fraction(row["s"])

    if not (Fraction(0, 1) < t_hi <= Fraction(1, 10)):
        raise ValueError("t_hi out of (0, 1/10]")
    d_hi = Fraction(7, 1) * t_hi
    if not (d_hi <= d0):
        raise ValueError("Hierarchy error constraint 7*t_hi <= d0 violated")

    alpha = two * d0
    V_star = Fraction(1, 2) + q * h
    f = (
        one
        - (two * ((q + one) * h + two * d0 * h)) / (one + two * q * h)
        - Fraction(1, 10**11)
    )
    theta = (one - r0) * (one - two * r0 - two * d0) / (one + d0) - Fraction(1, 10**9)
    chi = theta * r0
    gamma = one - chi
    sigma = chi + two * chi * chi + d0
    denom_rho = one - sigma - two * d0
    if denom_rho <= 0:
        raise ValueError("rho denominator nonpositive")
    rho = one - (
        sigma + Fraction(5, 1) * d0 + two * d0 * sigma + Fraction(6, 1) * d0 * d0
    ) / denom_rho
    a = p * r0 * (theta * rho - two * d0 / r0 - Fraction(1, 10**9))
    a4 = p * (one - gamma * (one + alpha))
    a_b = p * (s - (one + d0) * (Fraction(7, 4) + h / two + Fraction(3, 2) * d0) - two * d0 * s)

    # Section 3 sanity inequalities
    if not (a > 0 and a4 >= a):
        raise ValueError("Top-edge lower bound a4 >= a > 0 failed")
    if not (a_b > a4 and sigma < Fraction(1, 10)):
        raise ValueError("a_b > a4 or sigma < 0.1 failed")
    if not (Fraction(0, 1) < gamma < one and Fraction(0, 1) < f < one):
        raise ValueError("gamma or f out of (0, 1)")
    if not (gamma * f > Fraction(92, 100)):
        raise ValueError("gamma*f > 0.92 failed")
    if not (V_star < Fraction(9, 10)):
        raise ValueError("V_star < 0.9 failed")

    # Section 4: Max-flow / min-cut capacity reservation
    V_star_f = V_star * f
    # Verify exact algebraic identity (1 + 2*d0)*(1/2 - h) - V_star*f == d0 + V_star/10^11
    lhs_id = (one + two * d0) * (Fraction(1, 2) - h) - V_star_f
    rhs_id = d0 + V_star * Fraction(1, 10**11)
    if lhs_id != rhs_id:
        raise ValueError("Exact V_star*f identity mismatch")
    if not (u_star > Fraction(1, 10) and z0 > 0):
        raise ValueError("u_star > 0.1 and z0 > 0 required")
    if not (Fraction(1, 5) + z0 <= V_star_f and f * u_star + z0 <= V_star_f):
        raise ValueError("Chosen endpoint demand <= V_star * f failed")
    if not (d0 * (Fraction(1, 2) - d0) > 0):
        raise ValueError("Proper subset W max-flow margin failed")
    slope_n = one - Fraction(1, 4) - h / two - (Fraction(1, 10) + z0)
    sup_5 = Fraction(4, 1) - d0 / two - Fraction(5, 2) * (Fraction(1, 2) + h)
    dem_5 = two + d0 + Fraction(5, 1) * (Fraction(1, 10) + z0)
    if not (slope_n > 0 and sup_5 > dem_5):
        raise ValueError("n >= 5 supply > demand failed")
    sup_4_1 = Fraction(3, 1) - d0 / two - (Fraction(1, 2) + h)
    dem_4_1 = two + d0 + Fraction(4, 1) * (Fraction(1, 10) + z0)
    if not (sup_4_1 > dem_4_1):
        raise ValueError("n = 4 (<=1 bad) supply > demand failed")
    if not (two - Fraction(3, 1) * V_star > Fraction(1, 10)):
        raise ValueError("n = 4 (2 bad) U_v > 0.1 failed")
    sup_4_2 = two - two * h - d0 / two
    dem_4_2 = f * (two + d0) + Fraction(4, 1) * z0
    if not (sup_4_2 > dem_4_2):
        raise ValueError("n = 4 (2 bad) supply > demand failed")

    # Section 6: Exact upper bound on same-tree payment coefficient C_6(t_hi)
    sp_fac = (s * p) / (one - d_hi / two)
    if not (sp_fac < Fraction(2, 10**5)):
        raise ValueError("Eq (13) sp/(1 - d/2) < 2e-5 failed")
    C6 = (
        Fraction(5, 1) * (one + t_hi + d_hi / two + (two + t_hi) * sp_fac)
        + Fraction(4, 1) * (Fraction(21, 1) * d_hi + (two + t_hi) * sp_fac * Fraction(28, 1))
    ) / (one - d_hi)
    b0 = a_b - C6 * t_hi
    if not (b0 > a4):
        raise ValueError("b0 > a4 failed")

    # Section 5: Four cases for g(delta S)
    # Upward good top edges use a (their LCA may be a 3-child degree node).
    if not (p * (gamma * f - Fraction(92, 100)) >= b0 - a and p * gamma * f >= b0):
        raise ValueError("Case 2 upward-edge dominance failed")
    case1 = a4 * (Fraction(3, 2) - h - u_star) + p * gamma * z0
    case2 = a4 * (Fraction(3, 2) - h) + u_star * (b0 - a4)
    case3 = a * (two - alpha * (two + d0)) / (one + a / p)
    case4 = b0 * (one - d_hi / two)
    g_deg = min(case1, case2, case3)
    g_poly = case4
    return g_deg, g_poly, C6


def verify_schedule(
    witness: dict,
    target_saving: Fraction = TARGET_SAVING,
) -> dict:
    one = Fraction(1, 1)
    two = Fraction(2, 1)

    d0 = Fraction(witness["d0"])
    H = Fraction(witness["H"])
    if not (Fraction(0, 1) < H <= Fraction(1, 10)):
        raise ValueError("H out of (0, 1/10]")
    if not (Fraction(7, 1) * H <= d0):
        raise ValueError("Global hierarchy error cap 7*H <= d0 violated")

    song_rows = witness["song_rows"]
    intervals = witness["intervals"]
    if not intervals:
        raise ValueError("Empty interval schedule")

    prev_hi = Fraction(0, 1)
    total_saving = Fraction(0, 1)
    min_k: Fraction | None = None
    max_k: Fraction | None = None
    max_c6 = Fraction(0, 1)

    for idx, iv in enumerate(intervals):
        t_lo = Fraction(iv["t_lo"])
        t_hi = Fraction(iv["t_hi"])
        if t_lo != prev_hi:
            raise ValueError(f"Interval {idx} non-contiguous: t_lo != prev_t_hi")
        if not (t_lo < t_hi <= H):
            raise ValueError(f"Interval {idx} bounds invalid")
        prev_hi = t_hi

        lam = Fraction(iv["lambda"])
        if not (Fraction(0, 1) <= lam <= one):
            raise ValueError(f"Interval {idx} mixing weight lambda outside [0, 1]")

        r1_key = str(iv["row1"])
        r2_key = str(iv["row2"])
        if r1_key not in song_rows or r2_key not in song_rows:
            raise ValueError(f"Interval {idx} references unknown Song row")

        g_deg1, g_poly1, c6_1 = eval_row_bound(
            song_rows[r1_key], d0, t_hi, Fraction(iv["u1"]), Fraction(iv["z1"])
        )
        if lam == one:
            g_deg_mix = g_deg1
            g_poly_mix = g_poly1
            c6_mix = c6_1
        else:
            g_deg2, g_poly2, c6_2 = eval_row_bound(
                song_rows[r2_key], d0, t_hi, Fraction(iv["u2"]), Fraction(iv["z2"])
            )
            g_deg_mix = lam * g_deg1 + (one - lam) * g_deg2
            g_poly_mix = lam * g_poly1 + (one - lam) * g_poly2
            c6_mix = lam * c6_1 + (one - lam) * c6_2

        if c6_mix > max_c6:
            max_c6 = c6_mix

        k_i = min(g_deg_mix, g_poly_mix) / (two + t_hi)
        if min_k is None or k_i < min_k:
            min_k = k_i
        if max_k is None or k_i > max_k:
            max_k = k_i

        A_i = k_i / (one + k_i)
        B_i = Fraction(5, 1) * (two + t_hi) / (one - t_hi)
        if not (A_i - B_i * t_hi > 0):
            raise ValueError(f"Interval {idx} integrand A_i - B_i*t_hi <= 0")

        contrib = (
            A_i * (t_hi - t_lo) - B_i * (t_hi * t_hi - t_lo * t_lo) / two
        ) / ((two + t_hi) * (two + t_hi))
        total_saving += contrib

    if prev_hi != H:
        raise ValueError("Schedule does not cover [0, H]")
    if not (total_saving > target_saving):
        raise ValueError(
            f"Saving {fmt_dec(total_saving, 24)} did not exceed target {fmt_dec(target_saving, 24)}"
        )

    assert min_k is not None and max_k is not None
    return {
        "d0": fmt_dec(d0, 12),
        "H": fmt_dec(H, 14),
        "intervals_checked": len(intervals),
        "song_rows_used": sorted(int(k) for k in song_rows.keys()),
        "k_min": fmt_dec(min_k, 16),
        "k_max": fmt_dec(max_k, 16),
        "C6_max": fmt_dec(max_c6, 12),
        "saving_exact_24d": fmt_dec(total_saving, 24),
        "target_saving_24d": fmt_dec(target_saving, 24),
        "bound_certified": "C_75a <= 3/2 - 5.068961 * 10^-18",
    }


def main() -> None:
    t0_ns = time.monotonic_ns()
    with WITNESS_PATH.open("r", encoding="utf-8") as f:
        witness = json.load(f)

    res = verify_schedule(witness)

    controls: dict[str, str] = {}

    # NC1: Overtight saving target above exact certified value
    try:
        verify_schedule(witness, target_saving=Fraction(5068962, 10**24))
        raise AssertionError("NC1 unexpectedly passed")
    except ValueError as e:
        controls["NC1_overtight_target"] = f"REFUSED: {e}"

    # NC2: Violate hierarchy error cap 7*H <= d0
    try:
        w2 = copy.deepcopy(witness)
        w2["d0"] = "139/10000000000"
        verify_schedule(w2)
        raise AssertionError("NC2 unexpectedly passed")
    except ValueError as e:
        controls["NC2_hierarchy_cap_violated"] = f"REFUSED: {e}"

    # NC3: Push final endpoint past integrand zero (A_i - B_i*t_hi <= 0)
    try:
        w3 = copy.deepcopy(witness)
        w3["H"] = "205/100000000000"
        w3["intervals"][-1]["t_hi"] = "205/100000000000"
        verify_schedule(w3)
        raise AssertionError("NC3 unexpectedly passed")
    except ValueError as e:
        controls["NC3_integrand_negative"] = f"REFUSED: {e}"

    # NC4: Violate chosen endpoint demand f*u_star + z0 <= V_star*f
    try:
        w4 = copy.deepcopy(witness)
        w4["intervals"][0]["z1"] = "1/100"
        verify_schedule(w4)
        raise AssertionError("NC4 unexpectedly passed")
    except ValueError as e:
        controls["NC4_reservation_demand_exceeded"] = f"REFUSED: {e}"

    # NC5: Violate n >= 5 / n = 4 supply > demand via large z0
    try:
        w5 = copy.deepcopy(witness)
        w5["intervals"][0]["u1"] = "40/100"
        w5["intervals"][0]["z1"] = "50/1000"
        verify_schedule(w5)
        raise AssertionError("NC5 unexpectedly passed")
    except ValueError as e:
        controls["NC5_n4_n5_supply_exceeded"] = f"REFUSED: {e}"

    # NC6: Invalid mixing weight lambda > 1
    try:
        w6 = copy.deepcopy(witness)
        w6["intervals"][0]["lambda"] = "101/100"
        verify_schedule(w6)
        raise AssertionError("NC6 unexpectedly passed")
    except ValueError as e:
        controls["NC6_invalid_mixing_weight"] = f"REFUSED: {e}"

    # NC7: Non-contiguous partition (gap between intervals)
    try:
        w7 = copy.deepcopy(witness)
        w7["intervals"][1]["t_lo"] = w7["intervals"][1]["t_hi"]
        verify_schedule(w7)
        raise AssertionError("NC7 unexpectedly passed")
    except ValueError as e:
        controls["NC7_partition_gap"] = f"REFUSED: {e}"

    assert len(controls) == 7
    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1_000_000

    receipt = {
        "constant": "C_75a",
        "status": "CERTIFIED_PASS",
        "result": res,
        "negative_controls_refused": len(controls),
        "negative_controls": controls,
        "runtime_arch": platform.machine(),
        "runtime_os": platform.system(),
        "python_version": platform.python_version(),
        "elapsed_ms": elapsed_ms,
    }
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
