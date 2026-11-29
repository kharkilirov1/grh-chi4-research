"""Geometric controls for the filter.  These are NOT candidates supplied by Qwen."""


def tail_lemma(data, parameters):
    """Check sum_{K <= k < M} gamma_k >= finite block_c(K,M).

    The 13 one-step cases are identities by the definition of gamma, so a
    numerical equality test would lose information.  The 78 longer blocks are
    checked with the supplied uncertainty guard.  Empty blocks are also exact.
    """
    if parameters:
        return {"truth": "UNKNOWN", "reason": "This fixed geometric control takes no fitted parameters"}
    multi = []
    structural = []
    for K in data.ks[:-1]:
        for M in range(K+1, len(data.levels)):
            if M == K+1:
                # gamma was already constructed with a resolved positive
                # denominator (or the explicit exact zero convention).
                structural.append([K, M])
                continue
            total = data.gamma_sum(K, M)
            lower = data.block_c(K, M)
            margin = total-lower
            passed = total >= lower
            multi.append({"K": K, "M": M, "holds": passed, "margin": margin.diagnostic()})
    return {"truth": "TRUE" if all(row["holds"] for row in multi) else "FALSE",
            "reason": "Finite geometric tail lemma; it is expected to hold for real and twin models",
            "details": {"control_not_qwen_candidate": True,
                        "one_step_structural_identity_count": len(structural),
                        "one_step_blocks": structural,
                        "multi_step_numeric_check_count": len(multi),
                        "empty_blocks_are_zero_identities": True,
                        "minimum_multi_step_margin": min(row["margin"]["midpoint"] for row in multi),
                        "multi_step_checks": multi}}


def target_row_normalization(data, parameters):
    """Technical API control: <1,G_j/N> = <G_j/N,G_j/N> within 1e-20.

    This checks the target-row transformation and the survival branch.  It is
    not a candidate for the block objective, C, a limiting assertion, or GRH.
    """
    if parameters:
        return {"truth": "UNKNOWN", "reason": "The technical control uses fixed parameters"}
    tolerance = "1e-20"
    points = ((0, 1), (1, 3), (13, 24576))
    checks = []
    for k, j in points:
        difference = abs(data.pairings(k).b(j) - data.gram(k).entry(j, j))
        checks.append({"k": k, "N": data.level(k).N, "j": j,
                       "holds": difference <= tolerance, "absolute_difference": difference.diagnostic()})
    return {"truth": "TRUE" if all(c["holds"] for c in checks) else "FALSE",
            "reason": "Technical target-row normalization control; no analytic or infinite conclusion",
            "details": {"control_not_qwen_candidate": True,
                        "diagnostic_absolute_tolerance": tolerance, "checks": checks}}
