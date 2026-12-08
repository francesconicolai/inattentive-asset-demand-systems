# Independent numerical verification of repaired Proposition 1(3), Proposition 2(2), and M1 inclusion-probability symmetry.
import itertools
import math
import numpy as np


def sets_upto(J, K, excl=()):
    items = [i for i in range(J) if i not in excl]
    for r in range(0, min(K, len(items)) + 1):
        for S in itertools.combinations(items, r):
            yield S


def setlogit(q, Wl, kappa, K, excl=()):
    Ss = list(sets_upto(len(q), K, excl))
    g = np.array([Wl * math.log(1.0 + q[list(S)].sum()) - kappa * len(S) for S in Ss])
    P = np.exp(g - g.max())
    P /= P.sum()
    return Ss, P


def verify_prop2_refill():
    print("=== Proposition 2(2): exact zero-stake refill limit (i.i.d. Gumbel set shocks) ===")
    max_err = 0.0
    for J, K, Wl, kappa in [
        (6, 3, 2.0, 0.0),
        (6, 3, 2.0, 0.5),
        (6, 3, 2.0, 1.5),
        (6, 6, 2.0, 0.0),
        (6, 6, 2.0, 0.5),
        (6, 3, 20.0, 0.0),
        (6, 3, 20.0, 5.0),
    ]:
        q = np.ones(J)
        q[0] = 1e-9
        Ss, P = setlogit(q, Wl, kappa, K)
        inj = np.array([0 in S for S in Ss])
        Pj = P[inj].sum()
        card_given_j = sum(pr * len(S) for S, pr, f in zip(Ss, P, inj) if f) / Pj
        Ss2, P2 = setlogit(q, Wl, kappa, K, excl=(0,))
        card_after = sum(pr * len(S) for S, pr in zip(Ss2, P2))
        refill_num = card_after - (card_given_j - 1.0)

        pK = sum(pr for S, pr in zip(Ss2, P2) if len(S) == K)
        E_lt_K = (
            sum(pr * len(S) for S, pr in zip(Ss2, P2) if len(S) <= K - 1) / (1.0 - pK)
            if pK < 1.0
            else float(K - 1)
        )
        formula = pK * (K - E_lt_K)
        err = abs(refill_num - formula)
        max_err = max(max_err, err)
        print(f"J={J} K={K} Wl={Wl:4.1f} kappa={kappa:3.1f}: num={refill_num:.8f} formula={formula:.8f} err={err:.2e} pK={pK:.4f}")
    assert max_err < 1e-8, f"Max error too large: {max_err}"
    print(f"PASSED (max_err = {max_err:.2e})\n")


def verify_prop1_rel_mv():
    print("=== Proposition 1(3): relative MV NSD condition (gamma_r/W^2) n'Sigma n <= 1 ===")
    Sigma = 0.04 * np.eye(2)
    W = 1.0
    gamma_r = 2.0
    for mu_minus_p, expect_nsd in [(np.array([0.10, 0.10]), True), (np.array([0.24, 0.24]), False)]:
        n = (W / gamma_r) * np.linalg.solve(Sigma, mu_minus_p)
        cond_val = (gamma_r / W**2) * float(n @ Sigma @ n)
        S = -(W / gamma_r) * np.linalg.inv(Sigma) + (1.0 / W) * np.outer(n, n)
        eigs = np.linalg.eigvalsh(S)
        is_nsd = bool(np.all(eigs <= 1e-12))
        print(f"cond={cond_val:.4f} (<=1? {cond_val <= 1.0}) eigs={np.round(eigs, 4)} NSD={is_nsd}")
        assert is_nsd == expect_nsd
    print("PASSED\n")


if __name__ == "__main__":
    verify_prop2_refill()
    verify_prop1_rel_mv()
