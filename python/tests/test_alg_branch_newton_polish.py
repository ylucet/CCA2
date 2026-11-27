"""algBranch's Newton polish of the selected root (#138 note (b)): D-153's biconjugate face at
(-2.9921875, -1.98828125). Mirrors Rust tests/alg_branch_newton_polish.rs and MATLAB
algBranchTest/aQUARTICRootIsPolishedToTheExactValue.

The fibre there is a quartic whose two top roots are 0.014 apart; the constant term, a sum of terms
~1e8, is rounded in the double fibre, which moves the root 1e-8, and numpy's root of it was 7.4747943373
(1.3e-9 off the root of the rounded coefficients as well). The exact root is 7.47479432762609095...
(mpmath, 40 digits; sympy gives the same)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

from cca2.alg_branch import algBranch                  # noqa: E402

EXACT = 7.474794327626090951439765953853553649744
EXACT_LOW = 7.460845998476818          # the next root below, 0.014 away (not asked for to 1e-12)

# the biconjugate face of D-153 holding the point, {(i, j, k): coefficient of x^i y^j z^k}
D153 = {
    (2, 0, 0): -152476749, (1, 1, 0): 180232938, (1, 0, 0): -76834413, (0, 2, 0): -51389397,
    (0, 1, 0): 49142133, (0, 0, 0): -13934349, (3, 0, 0): -141626886, (2, 1, 0): 240493698,
    (1, 2, 0): -128004786, (4, 0, 0): -62146755, (3, 1, 0): 140334156, (2, 2, 0): -107374914,
    (0, 3, 0): 20653110, (1, 3, 0): 32844204, (0, 4, 0): -3366387, (5, 0, 0): -9689301,
    (4, 1, 0): 30597489, (3, 2, 0): -31006962, (2, 3, 0): 13319298, (1, 4, 0): -2390985,
    (0, 5, 0): 128925, (6, 0, 0): 441045, (5, 1, 0): 67122, (4, 2, 0): -533133,
    (3, 3, 0): 95388, (2, 4, 0): 173835, (1, 5, 0): -82350, (0, 6, 0): 10125,
    (2, 0, 1): -12744108, (1, 1, 1): 14391000, (1, 0, 1): 853686, (0, 2, 1): -4867884,
    (0, 1, 1): 691578, (0, 0, 1): 4252986, (3, 0, 1): -13300932, (2, 1, 1): 20528556,
    (1, 2, 1): -11207052, (4, 0, 1): -3729870, (3, 1, 1): 7803960, (2, 2, 1): -5890260,
    (0, 3, 1): 1936548, (1, 3, 1): 1807416, (0, 4, 1): -181710, (5, 0, 1): 84942,
    (4, 1, 1): 39402, (3, 2, 1): -89652, (2, 3, 1): -8940, (1, 4, 1): 30150,
    (0, 5, 1): -6750, (2, 0, 2): -239144, (1, 1, 2): 270288, (1, 0, 2): 1560528,
    (0, 2, 2): -150696, (0, 1, 2): -637776, (0, 0, 2): 1514052, (3, 0, 2): -442032,
    (2, 1, 2): 617872, (1, 2, 2): -326928, (0, 3, 2): 56880, (4, 0, 2): 4356,
    (3, 1, 2): 3696, (2, 2, 2): -3176, (1, 3, 2): -1680, (0, 4, 2): 900,
    (2, 0, 3): -17152, (1, 1, 3): 13824, (1, 0, 3): 84480, (0, 2, 3): -4864,
    (0, 1, 3): -39424, (0, 0, 3): 130304, (0, 0, 4): 4096
}


def test_selected_quartic_root_matches_the_exact_value():
    z = algBranch(D153, [[-2.9921875, -1.98828125]], -1)
    assert abs(z[0] - EXACT) <= 1e-12 * EXACT, (z, EXACT)


def test_polish_keeps_the_roots_order_and_the_other_root():
    z, info = algBranch(D153, [[-2.9921875, -1.98828125]], -1, wantInfo=True)
    assert abs(z[0] - EXACT) <= 1e-12 * EXACT, (z, EXACT)
    rr = info['allReal'][0]
    assert len(rr) == 2 and rr[0] < rr[1] and abs(rr[1] - z[0]) == 0, rr
    assert abs(rr[0] - EXACT_LOW) < 1e-6, rr


def test_well_conditioned_root_is_untouched():
    # (z - 1)(z - 2)(z - 3)(z - 4): well conditioned, so the gate skips the polish and the answer
    # is `roots`' own (3.9999999999999822), not an exact-fibre refinement
    import numpy as np
    P = {(0, 0, 4): 1, (0, 0, 3): -10, (0, 0, 2): 35, (0, 0, 1): -50, (0, 0, 0): 24}
    z = algBranch(P, [[0.5, 0.5]], -1)
    assert z[0] == max(np.roots([1, -10, 35, -50, 24]).real), z
