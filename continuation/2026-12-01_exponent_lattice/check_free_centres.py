"""Finite witness for the free centres, not an asymptotic bound or a GRH test."""
from collections import Counter
from itertools import product
from math import comb

PAIRS = {"*": (1, 2), "@": (3, -3)}  # (lower alphabet rank, step in log-coordinate model)
WORDS = ("***", "**5*", "*0**", "*0*5*", "******", "*0**5****", "0**5****0***",
         "***@@@", "*@*@*@", "***@@@**5*", "*@0*@5*@@")


def patterns(indices):
    for bits in product((0, 1), repeat=len(indices)):
        yield dict(zip(indices, bits))


def desc_weight(word, bits):
    letters = [PAIRS[a][0] + bits.get(i, 0) if a in PAIRS else int(a)
               for i, a in enumerate(word)]
    r = sum(x > y for x, y in zip(letters, letters[1:]))
    return (-1)**r * (1 + 3*r + r*r)  # deliberately not constant


def brute(word):
    """Independent full Boolean cube, no centres and no binomial grouping."""
    out = Counter()
    for bits in patterns([i for i, a in enumerate(word) if a in PAIRS]):
        x = sum(PAIRS[word[i]][1]*b for i, b in bits.items())
        out[x] += (-1)**sum(bits.values()) * desc_weight(word, bits)
    return out


def grouped(word, mutant, engagement):
    stars = [i for i, a in enumerate(word) if a in PAIRS]
    triples = []
    for a in PAIRS:
        seq = [i for i in stars if word[i] == a]
        triples.extend(zip(seq[::3], seq[1::3], seq[2::3]))
    centres = {c for _, c, _ in triples}
    out = Counter()
    for outer in patterns([i for i in stars if i not in centres]):
        free = Counter()
        locked = []
        for l, c, r in triples:
            A, B = (c == l+1), (r == c+1)
            delta = -int(A and outer[l] == 1) + int(B and outer[r] == 0)
            if not mutant:
                engagement["cases"].add((A, B))
                engagement["types"].add((A, B, delta == 0))
            if delta == 0 or mutant:
                free[word[c]] += 1
            else:
                locked.append(c)
        if not mutant:
            engagement["orders"].add(sum(free.values()))
            if len(free) == 2:
                engagement["two_axes"] += 1
        for locked_bits in patterns(locked):
            fixed = {**outer, **locked_bits}
            x0 = sum(PAIRS[word[i]][1]*b for i, b in fixed.items())
            w0 = (-1)**sum(fixed.values()) * desc_weight(word, fixed)
            for i in range(free["*"] + 1):
                for j in range(free["@"] + 1):
                    x = x0 + PAIRS["*"][1]*i + PAIRS["@"][1]*j
                    out[x] += w0 * (-1)**(i+j) * comb(free["*"], i) * comb(free["@"], j)
    return out


def clipped(table, lo, hi):
    # Hard cut AND nonconstant test on the summed coordinate, including oblique cuts on two axes.
    return sum(y * (x*x - 3*x + 2) for x, y in table.items() if lo <= x <= hi)


def main():
    ntests = rejected = 0
    example = None
    engagement = dict(cases=set(), types=set(), orders=set(), two_axes=0)
    for word in WORDS:
        ref = brute(word)
        actual = grouped(word, False, engagement)
        wrong = grouped(word, True, engagement)  # deliberately make even locked centres free
        assert ref == actual, (word, ref, actual)
        for lo in range(min(ref), max(ref)+1):
            for hi in range(lo, max(ref)+1):
                val = clipped(ref, lo, hi)
                assert val == clipped(actual, lo, hi)
                bad = clipped(wrong, lo, hi)
                if val != bad:
                    rejected += 1
                    if example is None:
                        example = (word, lo, hi, val, bad)
                ntests += 1
    assert len(engagement["cases"]) == 4 and len(engagement["types"]) == 7
    assert {0, 1, 2} <= engagement["orders"] and engagement["two_axes"] > 0
    assert rejected and example is not None
    print(f"words={len(WORDS)}; exact clipped sums={ntests}; all 4 adjacency types; "
          f"free counts={sorted(engagement['orders'])}; two-axis free groups={engagement['two_axes']}")
    print(f"all-centres-free mutant rejected on {rejected}/{ntests} cuts; "
          f"first (word,lo,hi,true,mutant)={example}")


if __name__ == "__main__":
    main()
