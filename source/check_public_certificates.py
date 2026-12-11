#!/usr/bin/env python3
"""Read-only integrity and exact compatibility checks for the public Q15 pack.

This module uses only Python's standard library.  It checks the primary
certificate receipts, their retained dependency bytes, and the rational
inequalities that connect them.  It does not run the certificate producers,
recompute the FFT, or independently prove the analytic lemmas.  A PASS from
this module is not a new analytic or numerical certification.

The release verifier separately checks the public manifest and source pins.
Historical proof texts and internal review notes are not prerequisites here.
"""

from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import hashlib
import json
import re
import sys


class CertificateError(ValueError):
    """A required receipt, dependency, or exact compatibility check failed."""


EVIDENCE = "evidence/counterfeit_q/"
CONT = EVIDENCE + "continuation_20261202/"
KERNEL_SHA256 = "5f72f93e9ca4e77c33e1f18d566ea73f2108dd53574b3b395bf133c99672ff93"
KERNEL_VALUES = 393217
KERNEL_BYTES = KERNEL_VALUES * 4 * 8

RECEIPTS = {
    "initial_strip": (EVIDENCE + "certification/initial_strip_receipt.json", "PASSED"),
    "fold": (EVIDENCE + "output/Q15_Collision_Interval_Certificate.json", "PASS"),
    "journal": ("JOURNAL_COLLISION_RECEIPT.json", "PASS_JOURNAL_COLLISION"),
    "outer": (EVIDENCE + "output/Q15_Moving_Disk_Certificate.json", "PASS"),
    "low": (CONT + "finite_bridge/Q15_T219_800_Low_Remainder_Certificate.json", "PASS"),
    "moving": (CONT + "finite_bridge/Q15_T219_800_Moving_Disk_Certificate.json", "PASS"),
    "quadrature": (CONT + "finite_bridge/Q15_FFT_QUADRATURE_RECEIPT.json", "PASS"),
    "roundoff": (CONT + "validated_fft/FFT_ERROR_AND_INTERPOLATION_REVIEW.json",
                 "PASS_INDEPENDENT_FFT_ERROR_AND_INTERPOLATION_CHECKS"),
    "fft": (CONT + "validated_fft/FFT_BRIDGE_RECEIPT.json", "PASS_FINITE_BRIDGE"),
    "analytic_tail": (CONT + "tail_analytic/HEATED_AFE_CONSTANTS.json", "PASS_HEATED_AFE_SCALAR_CONSTANTS"),
    "arithmetic_tail": (CONT + "global_route/smoothed_arithmetic_certificate.json", "PASS_SMOOTHED_MAIN_SUM_ARITHMETIC"),
    "exact_audit": (CONT + "claude_audit/independent_exact_audit_receipt.json", "PASS"),
}


def _require(condition, message):
    # Deliberately not an assert: verification also works under python -O.
    if not condition:
        raise CertificateError(message)


def _fraction(value):
    """Read an exact rational, including the receipts' simple 1/10^n notation."""
    _require(not isinstance(value, bool), "A Boolean was supplied as a number")
    text = str(value).strip()
    match = re.fullmatch(r"(-?\d+)/10\^(\d+)", text)
    if match:
        return Fraction(int(match[1]), 10 ** int(match[2]))
    return Fraction(text)


def _interval(value):
    if isinstance(value, str):
        text = value.strip()
        _require(text.startswith("[") and text.endswith("]"), "Malformed interval")
        value = text[1:-1].split(",")
    _require(isinstance(value, (list, tuple)) and len(value) == 2, "Expected two interval endpoints")
    low, high = map(_fraction, value)
    _require(low <= high, "Reversed interval")
    return low, high


def _abs_upper(value):
    return max(map(abs, _interval(value)))


def _contains(outer, inner, strict=False):
    a, b = _interval(outer)
    c, d = _interval(inner)
    return a < c <= d < b if strict else a <= c <= d <= b


def _json_object(pairs):
    result = {}
    for key, value in pairs:
        _require(key not in result, "Duplicate JSON member: " + key)
        result[key] = value
    return result


def _invalid_constant(value):
    raise CertificateError("Non-finite JSON number: " + value)


def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"), parse_float=Decimal,
                      parse_constant=_invalid_constant, object_pairs_hook=_json_object)


def _digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _no_false_flags(value, label):
    if isinstance(value, dict):
        for key, item in value.items():
            _no_false_flags(item, label + "." + key)
    elif isinstance(value, list):
        for index, item in enumerate(value):
            _no_false_flags(item, label + "[" + str(index) + "]")
    elif isinstance(value, bool):
        _require(value is True, "False receipt flag: " + label)


def _required_flags(receipt, required, label):
    flags = receipt["checks"]
    _require(isinstance(flags, dict) and set(required) <= set(flags), label + ": missing required check flags")
    for name in required:
        _require(flags[name] is True, label + ": check is not Boolean true: " + name)


def verify_certificates(root: Path) -> dict:
    """Return a JSON-serializable report, or raise CertificateError; write nothing.

    Receipt dependency hashes are checked against the files present at ``root``.
    This also permits a working copy whose producers have regenerated coherent
    receipts.  The immutable released kernel is checked against its published
    SHA-256 as well as the current bridge receipt.  Release sealing is handled
    by the separate manifest verifier.
    """
    root = Path(root).resolve()
    _require(root.is_dir(), "Publication root does not exist")
    checks = []
    hash_checks = []

    def check(condition, message):
        _require(condition, message)
        checks.append(message)

    def path(relative):
        _require(isinstance(relative, str) and relative and not Path(relative).is_absolute(),
                 "Expected a relative publication path")
        resolved = (root / relative).resolve()
        _require(resolved.is_relative_to(root), "Dependency escapes publication root: " + relative)
        _require(resolved.is_file(), "Missing public dependency: " + relative)
        return resolved

    def bind(relative, expected, label):
        _require(isinstance(expected, str) and re.fullmatch(r"[0-9a-f]{64}", expected) is not None,
                 "Malformed SHA-256 in " + label)
        check(_digest(path(relative)) == expected, label + ": SHA-256 matches " + relative)
        hash_checks.append(relative)

    try:
        data = {}
        for name, (relative, status) in RECEIPTS.items():
            item = _read_json(path(relative))
            check(isinstance(item, dict) and item.get("status") == status, name + ": required successful status")
            _no_false_flags(item, name)
            data[name] = item

        fold, journal = data["fold"], data["journal"]
        low, moving, outer_receipt = data["low"], data["moving"], data["outer"]
        fft, quad, rounding = data["fft"], data["quadrature"], data["roundoff"]
        analytic, arithmetic, audit = data["analytic_tail"], data["arithmetic_tail"], data["exact_audit"]
        f = _fraction

        # Primary receipt dependencies, not historical aggregate manifests.
        for item, field, dependency in [
            (outer_receipt, "collision_certificate_sha256", "fold"),
            (moving, "collision_certificate_sha256", "fold"),
            (moving, "outer_dependency_sha256", "outer"),
            (low, "moving_disk_certificate_sha256", "outer"),
        ]:
            bind(RECEIPTS[dependency][0], item[field], field)
        evaluator = path(EVIDENCE + "verification/certify_q15_collision.py").read_bytes()
        for item, source in [
            (outer_receipt, EVIDENCE + "verification/certify_q15_moving_disks.py"),
            (low, CONT + "finite_bridge/certify_t219_800_low_remainder.py"),
            (moving, CONT + "finite_bridge/certify_t219_800_moving_disks.py"),
        ]:
            actual = hashlib.sha256(path(source).read_bytes() + evaluator).hexdigest()
            check(item["verifier_identity"] == actual, "Source/evaluator identity: " + source)

        journal_dependencies = {EVIDENCE + "verification/certify_q15_collision.py", "journal_collision.py"}
        check(set(journal["source_sha256"]) == journal_dependencies, "Journal collision dependency set")
        for relative, sha in journal["source_sha256"].items():
            bind(relative, sha, "journal collision dependency")
        quadrature_dependencies = {"certify_fft_quadrature.py", "../validated_fft/theta_kernel.cpp"}
        check(set(quad["dependencies_sha256"]) == quadrature_dependencies, "Quadrature dependency set")
        for relative, sha in quad["dependencies_sha256"].items():
            bind(CONT + "finite_bridge/" + relative, sha, "quadrature dependency")
        fft_dependencies = {
            RECEIPTS["quadrature"][0], RECEIPTS["roundoff"][0],
            CONT + "validated_fft/theta_kernel.cpp",
            CONT + "validated_fft/certify_fft_bridge.py", "sections/computational_appendix.tex",
        }
        check(fft["dependency_paths_relative_to"] == "publication_root", "FFT dependency path base")
        check(set(fft["dependencies_sha256"]) == fft_dependencies, "FFT dependency set")
        for relative, sha in fft["dependencies_sha256"].items():
            bind(relative, sha, "FFT dependency")

        # C01: the receipt's exact rational phase bound and resulting strip.
        initial = data["initial_strip"]
        check(f(initial["sigma"]) == Fraction(6, 5), "C01 convergence line")
        check(initial["sieve_limit"] == 10_000_000 and initial["prime_residue_classes"] == [2, 8]
              and initial["finite_prime_count"] == 166260, "C01 finite prime enumeration parameters")
        phase = f(initial["finite_phase_upper_fraction"]) + f(initial["tail_phase_upper_fraction"])
        check(phase == f(initial["full_phase_upper_fraction"]), "C01 exact head/tail sum")
        pi_lower = f(initial["pi_lower"])
        check(pi_lower == Fraction(314159, 100000) and phase < pi_lower, "C01 strict phase inequality")
        check(f(initial["strict_margin_over_full_upper"]) == pi_lower - phase, "C01 exact positive margin")

        # C02: the short box printed in the manuscript and its older uniqueness box.
        _required_flags(fold, {"strict_krawczyk_inclusion", "jacobian_contraction",
                              "nondegenerate_double_zero", "analytic_error_budget"}, "fold")
        _required_flags(journal, {"uniform_analytic_error_paid", "strict_contraction", "strict_inclusion",
                                 "positive_second_derivative", "refined_enclosure_inside_published_box",
                                 "published_box_inside_initial_contraction_box",
                                 "published_box_inside_original_uniqueness_box"}, "journal")
        printed = [
            ["30.434670862075221588457977061089", "30.434670862075221588457977061090"],
            ["0.305270713024307340259337414216", "0.305270713024307340259337414217"],
        ]
        check([_interval(x) for x in journal["published_short_box"]] == [_interval(x) for x in printed],
              "C02 published collision box agrees with the theorem")
        old_boxes = [fold["root_x_interval"], fold["root_t_interval"]]
        initial_boxes = journal["initial_directed_box"]
        refined = journal["refined_root_enclosure"]
        centres = list(map(f, journal["centre_exact_decimal_rationals"]))
        radius = f(journal["initial_radius_exact"])
        check(radius == f("1e-30") == f(fold["radius_each_coordinate"]), "C02 original and journal initial radii")
        for index in range(2):
            a, b = _interval(printed[index])
            check(b - a == f("1e-30"), "C02 printed box width, coordinate " + str(index))
            check(_contains(initial_boxes[index], printed[index], strict=True)
                  and _contains(old_boxes[index], printed[index], strict=True)
                  and _contains(printed[index], refined[index], strict=True),
                  "C02 nested root enclosures, coordinate " + str(index))
            check(_contains(initial_boxes[index], (centres[index] - radius, centres[index] + radius)),
                  "C02 initial directed rounding, coordinate " + str(index))
            check(_abs_upper(journal["krawczyk_image_displacement"][index]) < f("1e-36") < radius,
                  "C02 strict Krawczyk displacement, coordinate " + str(index))
            displacement = _interval(journal["krawczyk_image_displacement"][index])
            check(_contains(refined[index], (centres[index] + displacement[0], centres[index] + displacement[1])),
                  "C02 refined box includes Krawczyk image, coordinate " + str(index))
            check(_abs_upper(fold["krawczyk_displacement"][index]) < radius
                  and 0 <= f(fold["jacobian_contraction_row_norms"][index]) < 1,
                  "C02 original contraction and inclusion, coordinate " + str(index))
        matrix = journal["integer_preconditioner"]
        check(matrix == [[55682824, 20813863], [-20813863, 0]], "C02 published preconditioner")
        determinant = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
        check(f(journal["preconditioner_determinant_exact"]) == determinant != 0, "C02 nonsingular preconditioner")
        check(len(journal["I_minus_YJ"]) == 2 and all(len(row) == 2 for row in journal["I_minus_YJ"]),
              "C02 contraction matrix dimensions")
        check(all(_abs_upper(entry) < f("1e-6") for row in journal["I_minus_YJ"] for entry in row)
              and all(sum(_abs_upper(entry) for entry in row) < f("2e-6") for row in journal["I_minus_YJ"]),
              "C02 exact matrix contraction bounds")
        check(f(journal["strict_entry_bound"]) == f("1e-6")
              and f(journal["strict_induced_infinity_norm_bound"]) == f("2e-6")
              and f(journal["strict_fixed_point_displacement_bound"]) == f("1e-36"), "C02 stated contraction allowances")
        hxx = _interval(journal["Hxx_enclosure_on_initial_box"])
        check(_interval(journal["published_Hxx_bounds"]) == (f("48e-9"), f("49e-9"))
              and f("48e-9") < hxx[0] <= hxx[1] < f("49e-9")
              and _interval(fold["Hxx_box"])[0] > 0, "C02 nondegenerate fold")
        for name, item in [("fold", fold), ("journal", journal)]:
            errors = item["analytic_errors"]
            check(_interval(errors["trapezoidal"])[1] + _interval(errors["theta_truncation"])[1]
                  + f("1e-300") < f("1e-55") and _interval(errors["total"])[1] < f("1e-55"),
                  "C02 paid analytic error for " + name)

        # C03 and C04: all-times disk counts and identity of the low-rectangle zero.
        t0, strip, collapse = Fraction(219, 800), Fraction(1, 4), Fraction(61, 200)
        check(t0 + strip * strip / 2 == collapse, "Exact unmarked-zero collapse clock")
        for item, key in [(low, "time_exact"), (fft, "time"), (quad, "time"), (analytic, "time"), (arithmetic, "t")]:
            check(f(item[key]) == t0, "Common initial time: " + key + " in " + item["status"])
        tlo, thi = _interval(fold["root_t_interval"])
        check(collapse < tlo <= thi < f("0.30527071302431")
              and collapse < _interval(printed[1])[0], "Collapse precedes the certified collision")
        check(len(outer_receipt["circles"]) == 2 and {c["name"] for c in outer_receipt["circles"]} == {"outer", "inner"}
              and len(moving["circles"]) == 1, "C04 required circles present")
        outer = next(c for c in outer_receipt["circles"] if c["name"] == "outer")
        old_inner = next(c for c in outer_receipt["circles"] if c["name"] == "inner")
        inner = moving["circles"][0]
        check(_interval(outer["time_interval"])[0] <= t0 and _interval(outer["time_interval"])[1] > thi
              and _interval(old_inner["time_interval"])[0] <= t0 <= _interval(old_inner["time_interval"])[1]
              and _interval(inner["time_interval"]) == (t0, collapse), "C04 all required time intervals overlap")
        check(f(outer["radius"]) == Fraction(3, 4)
              and f(old_inner["radius"]) == f(inner["radius"]) == Fraction(1, 2)
              and 2 * f(inner["radius"]) ** 2 < f(outer["radius"]) ** 2, "C04 moving disks fit inside outer disks")
        for circle in [outer, old_inner, inner]:
            check(f(circle["positive_center"]) == Fraction(61, 2) and f(circle["negative_center"]) == Fraction(-61, 2)
                  and circle["zeros_each_disk_counting_multiplicity"] == 2
                  and circle["winding_reference"]["winding_number"] == 2
                  and 0 <= f(circle["maximum_image_disk_relative_radius_upper"]) < 1,
                  "C04 disk count and image clearance: " + circle["name"])
            check(circle["accepted_cells"] == circle["arcs"] * circle["time_slabs"], "C04 cell coverage: " + circle["name"])
            crossings = circle["winding_reference"]["positive_ray_crossings"]
            check(sum(c["orientation"] for c in crossings) == 2
                  and all(c["orientation"] in (-1, 1) and _interval(c["crossing_real"])[0] > 0 for c in crossings),
                  "C04 positive-ray crossing consistency: " + circle["name"])
        for item in [outer_receipt, moving]:
            check(_interval(item["collision_time_interval"]) == (tlo, thi), "C04 referenced collision time")
            check(item["accepted_space_time_cells"] == sum(c["accepted_cells"] for c in item["circles"]),
                  "C04 total accepted cell count")
        check(_contains((30, 31), fold["root_x_interval"], strict=True), "C04 fold inside the inner disk")
        rectangle = {key: f(value) for key, value in low["rectangle_exact"].items()}
        check(rectangle == {"left": Fraction(-1, 10), "right": Fraction(40), "bottom": strip, "top": Fraction(13, 10)},
              "C03 low rectangle coordinates")
        check(low["winding_number"] == 1 and low["boundary_segments"] == 338
              and 0 <= f(low["max_image_disk_relative_radius_upper"]) < 1, "C03 low contour count and clearance")
        disk = low["marked_root_disk"]
        zx, zy, rr = f(disk["center_real"]), f(disk["center_imag"]), f(disk["radius_exact"])
        check(rr > 0 and disk["zero_count_in_disk"] == 1
              and f(disk["Rouche_residual_upper"]) < f(disk["Rouche_linear_lower"]), "C03 isolated marked zero")
        check(rectangle["left"] < zx - rr < zx + rr < rectangle["right"]
              and rectangle["bottom"] < zy - rr < zy + rr < rectangle["top"]
              and rr < Fraction(1, 2)
              and (zx - Fraction(61, 2)) ** 2 + zy ** 2 < (Fraction(1, 2) - rr) ** 2,
              "C03 marked disk lies in the rectangle and inner disk")

        # C05 and C06: compatible infinite-tail domains and strict error margin.
        y_domain = (strip, Fraction(61, 50))
        check(_interval(analytic["paired_y_domain"]) == _interval(arithmetic["y_interval"]) == y_domain,
              "C05/C06 matching paired-height domains")
        check(_interval(analytic["sigma_domain"]) == (Fraction(-11, 100), Fraction(111, 100)), "C05 functional-equation strip")
        check(analytic["N_lower"] <= 30000 and arithmetic["N_interval"] == ["30000", "infinity"], "C05/C06 common tail threshold")
        check(len(arithmetic["compact_bins"]) == 2
              and [_interval(b["N_interval"]) for b in arithmetic["compact_bins"]]
              == [(Fraction(30000), Fraction(33000)), (Fraction(33000), Fraction(40000))], "C06 compact intervals cover the tail seam")
        margin_rows = arithmetic["compact_bins"] + [arithmetic["uniform_from_40000"]]
        check(all(_interval(row["main_margin"])[0] > Fraction(1, 8) for row in margin_rows), "C06 all three main margins exceed 1/8")
        check(_interval(analytic["combined_error_envelope_at_N0"])[1] < Fraction(49, 1000)
              and Fraction(49, 1000) + f("1e-999") < Fraction(1, 20)
              and Fraction(1, 8) - Fraction(1, 20) == Fraction(3, 40), "C05/C06 positive final tail margin")

        # C07: the quadrature receipt is for this exact bridge and this domain.
        check(fft["normalisation"] == "g(z)=exp(phi*z)H_t(z)"
              and fft["phi"] == quad["phi"] == "pi/4-1/5000"
              and f(fft["h"]) == f(quad["h"]) == Fraction(1, 65536)
              and f(fft["U"]) == f(quad["U"]) == 6, "C07 matching heat kernel and quadrature parameters")
        check(quad["z_domain"] == "|Re z| <= 100000, |Im z| <= 3/2", "C07 quadrature domain")
        check(f(quad["R2_exact_head"]) <= f(quad["R2_exact_head_plus_tail"]) < Fraction(27, 10)
              and f(quad["R2_upper_assigned"]) == Fraction(27, 10), "C07 quadratic-form coefficient bound")
        check(_interval(quad["full_line_boundary_L1_bound"])[1] < f(quad["full_line_boundary_L1_assigned"])
              == 150000000000000000, "C07 boundary L1 budget")
        check(_interval(quad["infinite_trapezoid_alias_bound"])[1] + _interval(quad["omitted_node_tail_bound"])[1]
              < f(quad["total_uniform_error_assigned"]) == Fraction(1, 1000), "C07 uniform quadrature error")
        check(_interval(quad["base_modular_theta_tail_bound"])[1] < f("1e-169") < f("1e-120"), "C07 modular theta tail")
        required_quad_checks = {
            "frequency below first alias", "total quadrature and node tail < 0.001",
            "full-line analytic-boundary L1 < 1.5e17", "R2 head plus proven tail < 27/10",
            "base modular theta assigned tail 1e-120 is sufficient",
        }
        check(len(quad["passed_checks"]) == 31 and len(set(quad["passed_checks"])) == 31
              and required_quad_checks <= set(quad["passed_checks"]), "C07 required successful scalar checks recorded")

        # C08: identity and size of the archived directed kernel table.
        kernel_path = CONT + "validated_fft/kernel_E.bin"
        check(path(kernel_path).stat().st_size == KERNEL_BYTES, "C08 kernel table length")
        check(fft["kernel_sha256"] == KERNEL_SHA256, "C08 original kernel identity in FFT receipt")
        bind(kernel_path, KERNEL_SHA256, "C08 original kernel")

        # C09: exact scalar allowances and the four final successful curves.
        check(rounding["interpolation_nodes"] == list(range(-6, 8))
              and f(rounding["chord_correction_exact"]) < Fraction(36, 125)
              and f(rounding["lebesgue_bound_exact"]) < 3, "C09 interpolation constants")
        check(f(rounding["unit_root_error_upper"]) < Fraction(1, 2 ** 44)
              and f(rounding["butterfly_error_upper"]) < Fraction(1, 2 ** 43)
              and f(rounding["full_fft_error_upper"]) < Fraction(25, 2 ** 43)
              and f(rounding["side_dot_error_upper"]) < Fraction(1, 2 ** 40), "C09 roundoff scalar bounds")
        # These two JSON numbers encode binary64 constants from the producer.
        # Recover their exact binary values: the shortest decimal spelling of
        # 25*2^-43 is fractionally below that number when read as a decimal.
        check(Fraction.from_float(float(fft["twiddle_absolute_error"])) >= Fraction(1, 2 ** 44)
              and Fraction.from_float(float(fft["fft_round_factor"])) >= Fraction(25, 2 ** 43)
              and f(fft["analytic_quadrature_error_used"]) >= Fraction(1, 1000)
              and f(fft["analytic_quadrature_proved_bound"]) == Fraction(1, 1000), "C09 receipt pays required error budgets")
        kl, kr = fft["left_index"], fft["right_index"]
        check((kl, kr, fft["DFT_length"]) == (1629, 4000000, 2 ** 24), "C09 FFT length and endpoint indices")
        expected_curves = {"y=0.25": (3998371, 323), "y=1.25": (3998371, 2822), "left": (32, 246), "right": (32, 42472)}
        check(set(fft["curves"]) == set(expected_curves), "C09 exactly four boundary curves")
        for name, (segments, gap) in expected_curves.items():
            curve = fft["curves"][name]
            check(curve["segments"] == segments and curve["bad_count"] == 0 and curve["bad_indices"] == []
                  and f(curve["minimum_absolute_gap"]) > gap and f(curve["minimum_relative_gap"]) > 0,
                  "C09 all segments clear with the published margin: " + name)
            check(len(curve["winding_contribution"]) == 3
                  and all(type(n) is int for n in curve["winding_contribution"]), "C09 winding tuple: " + name)
        curves = fft["curves"]
        winding = curves["y=0.25"]["winding_contribution"][0] - curves["y=1.25"]["winding_contribution"][0]
        winding += curves["right"]["winding_contribution"][0] - curves["left"]["winding_contribution"][0]
        check(sum(c["segments"] for c in curves.values()) == 7996806 and winding == fft["total_winding"] == 0,
              "C09 full bridge segment count and oriented winding")

        # Exact spatial seams: low rectangle / FFT / infinite tail.
        global_strip_squared = Fraction(49, 25) - 2 * t0
        check(global_strip_squared == Fraction(113, 80)
              and global_strip_squared < Fraction(61, 50) ** 2 < Fraction(5, 4) ** 2 < Fraction(13, 10) ** 2,
              "Global strip fits the low, bridge and tail height domains")
        check(Fraction(kl, 128) * Fraction(22, 7) < 40 and Fraction(kr, 128) ** 2 * 15 > 120000 ** 2,
              "Low/bridge and bridge/tail horizontal overlaps")
        check(Fraction(kr + 10, 128) * Fraction(22, 7) < 100000
              and Fraction(1, 4) - Fraction(6, 32) > Fraction(-3, 2)
              and Fraction(5, 4) + Fraction(7, 32) < Fraction(3, 2), "All interpolation nodes remain in the proved quadrature domain")

        # Independent local lanes: retained files only, plus exact receipt algebra.
        retained_audit_sources = {"decimal_check.py", "cert_384_h7.json", "qcert.py", "test_ball.py",
                                  "cert_512_h8.json", "cert_t03_zero.json", "ball.py", "qcert_complex.py"}
        check(retained_audit_sources <= set(audit["source_sha256"]), "Fine audit lists every retained source dependency")
        for name in sorted(retained_audit_sources):
            bind(EVIDENCE + "claude_20261202/" + name, audit["source_sha256"][name], "fine audit retained dependency")
        constants = audit["analytic_constant_checks"]
        check(len(constants) == 29, "Fine audit has all 29 scalar checks")
        for name, item in constants.items():
            if "strict_bound" in item:
                check(f(item["upper"]) < f(item["strict_bound"]), "Fine scalar upper bound: " + name)
            elif "strict_lower" in item:
                check(f(item["lower"]) > f(item["strict_lower"]), "Fine scalar lower bound: " + name)
            else:
                check(f(item["third"]) < f(item["third_bound"])
                      and f(item["twice_second"]) < f(item["twice_second_bound"]), "Fine scalar power sums: " + name)
        check(len(audit["double_zero_lanes"]) == 2
              and {(lane["precision_bits"], lane["hs"]) for lane in audit["double_zero_lanes"]} == {(384, 7), (512, 8)},
              "Fine audit contains both independent precision lanes")
        fine_time_intervals = []
        for lane in audit["double_zero_lanes"]:
            bits, hs = lane["precision_bits"], lane["hs"]
            label = str(bits) + "_h" + str(hs)
            source = _read_json(path(EVIDENCE + "claude_20261202/cert_" + label + ".json"))
            replay = _read_json(path(CONT + "claude_audit/replay_" + label + ".json"))
            check(source == replay and source["verdict"] == lane["verdict"] == "PASS"
                  and lane["source_and_replay_json_structurally_identical"] is True
                  and lane["same_collision_as_prior_certificate_by_box_containment"] is True, "Fine source/replay agreement: " + label)
            _no_false_flags(source, label)
            check(source["precision_bits"] == bits and source["log2_inverse_step"] == hs
                  and source["nodes"] == 3 * 2 ** hs + 1, "Fine lane parameters: " + label)
            x, t, rad = f(source["x0"]), f(source["t0"]), f(source["box_radius"])
            check((x, t, rad) == (f(lane["center_x_exact"]), f(lane["center_t_exact"]), f(lane["initial_radius_exact"]))
                  and rad == f("1e-60"), "Fine exact centres and radius: " + label)
            for index, centre in enumerate([x, t]):
                fine_box = (centre - rad, centre + rad)
                check(_contains(printed[index], fine_box, strict=True) and _contains(old_boxes[index], fine_box, strict=True),
                      "Fine box identifies the published collision: " + label + ":" + str(index))
            # The source's short decimal bounds are display strings; the audit
            # supplies the directed tight endpoints used for exact checking.
            check(_contains((source["lower_bound_for_t_star"], source["upper_bound_for_t_star"]), lane["tight_t_interval"], strict=True),
                  "Fine displayed time bounds contain the exact audit enclosure: " + label)
            exact = {key: f(value) for key, value in lane["exact_test_quantities"].items()}
            check(set(exact) == {"normAf", "eps0", "normA", "kappa", "rho", "g2_low"}
                  and all(value >= 0 for value in exact.values()), "Fine exact quantity set: " + label)
            derivative_bound = source["constants"]["M_DERIV"]
            check(derivative_bound == 140000 and exact["kappa"] == exact["eps0"] + exact["normA"] * 4 * derivative_bound * rad
                  and exact["rho"] == exact["normAf"] + exact["kappa"] * rad
                  and exact["rho"] < rad and exact["kappa"] < 1 and exact["g2_low"] > 0, "Fine contraction arithmetic: " + label)
            balls = source["balls"]
            check(set(balls) == {"G_0", "G_1", "G_2", "G_3"}
                  and all(int(ball["rad_times_2^P"]) >= 0 for ball in balls.values()), "Fine integer ball records: " + label)
            g2 = balls["G_2"]
            g2_lower = Fraction(abs(int(g2["mid_times_2^P"])) - int(g2["rad_times_2^P"]), 2 ** bits) - 2 * derivative_bound * rad
            check(g2_lower == exact["g2_low"] > 0, "Fine exact nondegeneracy calculation: " + label)
            disp = f(lane["derived_displacement_exact"])
            delta = f(lane["simplified_displacement_bound_exact"])
            check(disp == exact["normAf"] / (1 - exact["kappa"]) < delta < rad, "Fine derived displacement: " + label)
            for centre, name in [(x, "tight_x_interval"), (t, "tight_t_interval")]:
                check(_contains(lane[name], (centre - delta, centre + delta)), "Fine directed endpoint rounding: " + label + ":" + name)
            fine_time_intervals.append(_interval(lane["tight_t_interval"]))
        check(max(bounds[0] for bounds in fine_time_intervals) <= min(bounds[1] for bounds in fine_time_intervals),
              "Fine precision lanes have overlapping time enclosures")

        source = _read_json(path(EVIDENCE + "claude_20261202/cert_t03_zero.json"))
        replay = _read_json(path(CONT + "claude_audit/replay_t03_zero.json"))
        zero = audit["t03_complex_zero"]
        check(source == replay and source["verdict"] == zero["verdict"] == "PASS"
              and zero["source_and_replay_json_structurally_identical"] is True
              and zero["domain_checked_exactly"] is True, "Marked t=3/10 zero source/replay agreement")
        _no_false_flags(source, "t03_complex_zero")
        x, y, rad = f(source["z0_re"]), f(source["z0_im"]), f(source["disc_radius"])
        check(f(source["t"]) == Fraction(3, 10) and rad == f("1e-50")
              and (x, y) == (f(zero["z_center_real"]), f(zero["z_center_imag"]))
              and abs(x) + rad < 31 and abs(y) + rad < Fraction(3, 25) and y - rad > 0,
              "Marked t=3/10 zero is nonreal and inside the analytic domain")
        residual, contraction = f(zero["newton_residual_exact"]), f(zero["contraction_exact"])
        displacement = f(zero["derived_displacement_exact"])
        check(residual >= 0 and 0 <= contraction < 1 and residual + contraction * rad < rad
              and displacement == residual / (1 - contraction) < f(zero["simplified_disk_radius_exact"]) == f("7e-71") < rad,
              "Marked t=3/10 zero exact contraction arithmetic")

        return {
            "status": "PASS_PUBLIC_CERTIFICATE_INTEGRITY_AND_EXACT_COMPATIBILITY",
            "scope": "Receipt integrity and exact compatibility only; no certificate-producer replay or independent analytic proof.",
            "primary_certificate_ids": ["C%02d" % number for number in range(1, 10)],
            "successful_checks": len(checks),
            "primary_and_audit_receipts": len(RECEIPTS),
            "fine_source_and_replay_receipts": 6,
            "dependency_hash_checks": len(hash_checks),
            "kernel_values": KERNEL_VALUES,
            "kernel_bytes": KERNEL_BYTES,
            "kernel_sha256": KERNEL_SHA256,
            "exact_time": "219/800",
            "collapse_clock": "61/200",
            "published_collision_box": printed,
            "fft_segments": sum(c["segments"] for c in curves.values()),
            "fft_winding": winding,
            "fine_lanes": [384, 512],
            "historical_proof_texts_required": False,
        }
    except CertificateError:
        raise
    except (KeyError, TypeError, ValueError, OSError, ArithmeticError) as error:
        raise CertificateError("Malformed or incompatible certificate input: " + str(error)) from error


if __name__ == "__main__":
    try:
        result = verify_certificates(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
    except CertificateError as error:
        print("FAIL: " + str(error), file=sys.stderr)
        raise SystemExit(1)
    print(json.dumps(result, indent=2))
