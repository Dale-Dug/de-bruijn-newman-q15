#!/usr/bin/env python3
"""Recompute the manuscript's short collision certificate without source edits.

The analytic theta and trapezoidal estimates are proved in the paper's
computational appendix. This certificate imports only the retained evaluator,
adds its own rational interval padding, and uses an INTEGER preconditioner.
No approximate Newton iteration or original PASS receipt is used.

Run from any directory: python3 /path/to/journal_collision.py
"""
from pathlib import Path
import hashlib
import json
import platform
import sys
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'evidence/counterfeit_q/verification/certify_q15_collision.py'
sys.path.insert(0, str(SOURCE.parent))
import certify_q15_collision as q


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    iv = q.IV
    iv.dps = 85
    I = iv.mpf
    centre_strings = [
        '30.4346708620752215884579770610896330076141',
        '0.3052707130243073402593374142166894993692',
    ]
    centre = [I(s) for s in centre_strings]
    radius = I(1) / 10**30
    displacement = I([-1, 1]) * radius
    box = [v + displacement for v in centre]
    assert box[0].a > 30 and box[0].b < 31
    assert box[1].a > 0 and box[1].b < 1

    # The paper proves these formulas uniformly for z in [30,31],
    # t in [0,1], and derivatives through order six.
    disc = 4 * I(10**29) / (iv.exp(64 * iv.pi) - 1)
    theta = (5 * 4**6 * iv.exp(16) * 96 * (I(4) / 3)
             * 129**3 * iv.exp(-I(8) * 129 / 5))
    tail = I(1) / 10**300
    analytic_error = disc + theta + tail
    assigned = I(1) / 10**55
    assert analytic_error.b < assigned.a
    padding = I([-1, 1]) * assigned

    table = q.build_table(iv)

    def evaluate(point):
        return [v + padding for v in q.evaluate(
            iv, table, *point, maxder=3, enclose=False)]

    hc = evaluate(centre)
    hb = evaluate(box)
    jacobian = [[hb[1], -hb[2]], [hb[2], -hb[3]]]
    Y = [[55682824, 20813863], [-20813863, 0]]
    A = [[I(int(i == j)) - sum(Y[i][k] * jacobian[k][j]
                              for k in range(2))
          for j in range(2)] for i in range(2)]
    K = [-sum(Y[i][k] * hc[k] for k in range(2))
         + sum(A[i][k] * displacement for k in range(2))
         for i in range(2)]

    # These are strict comparisons between directed interval endpoints.
    contraction_entry_bound = I(1) / 10**6
    fixed_point_displacement_bound = I(1) / 10**36
    contraction = all(abs(v).b < contraction_entry_bound.a
                      for row in A for v in row)
    inclusion = all(abs(v).b < fixed_point_displacement_bound.a for v in K)
    positive_hxx = hb[2].a > (I(48) / 10**9).b
    bounded_hxx = hb[2].b < (I(49) / 10**9).a
    assert contraction and inclusion and positive_hxx and bounded_hxx
    assert fixed_point_displacement_bound.b < radius.a
    assert Y[0][0] * Y[1][1] - Y[0][1] * Y[1][0] == 20813863**2

    refined = [centre[i] + K[i] for i in range(2)]
    short_box = [
        ['30.434670862075221588457977061089',
         '30.434670862075221588457977061090'],
        ['0.305270713024307340259337414216',
         '0.305270713024307340259337414217'],
    ]
    for v, (lo, hi) in zip(refined, short_box):
        assert v.a > I(lo).b and v.b < I(hi).a
    for centre_exact, (lo, hi) in zip(centre_strings, short_box):
        c = Fraction(centre_exact)
        r = Fraction(1, 10**30)
        assert c - r < Fraction(lo) < Fraction(hi) < c + r
    # The short box is inside the earlier uniqueness box; this explicitly
    # identifies the fold used by the immutable marked-circle certificates.
    old_centre = [
        I('30.434670862075221588457977061089633007614064092803447762502526589'),
        I('0.30527071302430734025933741421668949936919662459971549503767384451'),
    ]
    for old, (lo, hi) in zip(old_centre, short_box):
        assert I(lo).a > (old - radius).b
        assert I(hi).b < (old + radius).a

    receipt = {
        'status': 'PASS_JOURNAL_COLLISION',
        'scope': 'Unique nondegenerate real double zero in the paper collision box; local certificate only.',
        'normalisation': 'H_t(z)=C_t((1+iz)/2), partial_t H=-partial_z^2 H',
        'precision_decimal_digits': 85,
        'centre_exact_decimal_rationals': centre_strings,
        'initial_radius_exact': '1/10^30',
        'initial_directed_box': [q.render(v) for v in box],
        'integer_preconditioner': Y,
        'preconditioner_determinant_exact': str(20813863**2),
        'I_minus_YJ': [[q.render(v) for v in row] for row in A],
        'strict_entry_bound': '1/10^6',
        'strict_induced_infinity_norm_bound': '2/10^6',
        'krawczyk_image_displacement': [q.render(v) for v in K],
        'strict_fixed_point_displacement_bound': '1/10^36',
        'refined_root_enclosure': [q.render(v) for v in refined],
        'published_short_box': short_box,
        'Hxx_enclosure_on_initial_box': q.render(hb[2]),
        'published_Hxx_bounds': ['48/10^9', '49/10^9'],
        'analytic_errors': {
            'domain': 'x in [30,31], t in [0,1], derivative orders 0 through 6',
            'step_exact': '1/128',
            'retained_endpoint_exact': '4',
            'theta_terms_through': 128,
            'trapezoidal': q.render(disc),
            'theta_truncation': q.render(theta),
            'omitted_node_tail': '<1/10^300',
            'total': q.render(analytic_error),
            'assigned_padding_exact': '[-1/10^55,1/10^55]',
        },
        'checks': {
            'uniform_analytic_error_paid': True,
            'strict_contraction': contraction,
            'strict_inclusion': inclusion,
            'positive_second_derivative': positive_hxx,
            'refined_enclosure_inside_published_box': True,
            'published_box_inside_initial_contraction_box': True,
            'published_box_inside_original_uniqueness_box': True,
        },
        'source_sha256': {
            str(SOURCE.relative_to(HERE)): sha256(SOURCE),
            Path(__file__).name: sha256(Path(__file__)),
        },
        'runtime': {'python': platform.python_version(), 'mpmath': q.m.__version__},
    }
    destination = HERE / 'JOURNAL_COLLISION_RECEIPT.json'
    destination.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({
        'status': receipt['status'],
        'receipt': destination.name,
        'short_box': short_box,
        'krawczyk_displacement': receipt['krawczyk_image_displacement'],
    }, indent=2))


if __name__ == '__main__':
    main()
