#!/usr/bin/env python3
"""Exact integer certificate for orbit filling and its multiplicity obstruction."""
from pathlib import Path
import json
import sympy as s

I = s.eye(2)
S = s.Matrix([[0, 1], [1, 0]])
T = s.Matrix([[0, -1], [1, -1]])
Q = s.Matrix([[2, -1], [-1, 2]])
H = s.kronecker_product(Q, I)
group = [I, T, T**2, S, S*T, S*T**2]
assert T**3 == I and S**2 == I and S*T*S == T**2
assert all(g.T*Q*g == Q for g in group)
vec = lambda a: s.Matrix(list(a))  # Row-major; left action is g tensor I.

def cert(seed):
    orbit = s.Matrix.hstack(*[vec(g*seed) for g in group])
    _, pivots = orbit.rref()
    chosen = s.Matrix.hstack(*[orbit[:, j] for j in pivots])
    gram = chosen.T*H*chosen
    return dict(seed=[list(map(int, seed.row(i))) for i in range(2)],
                seed_flattening_rank=int(seed.rank()),
                orbit_rank=int(orbit.rank()),
                all_norms_squared=[int((vec(g*seed).T*H*vec(g*seed))[0]) for g in group],
                chosen_group_indices=list(pivots),
                chosen_coordinates=[list(map(int, chosen.row(i))) for i in range(4)],
                chosen_gram=[list(map(int, gram.row(i))) for i in range(gram.rows)],
                chosen_gram_det=int(gram.det()))

selected = s.Matrix.hstack(*[vec(g) for g in [I, S, T, S*T]])
assert selected.det() == -3
assert (selected.T*H*selected).det() == 81
assert all((vec(g).T*H*vec(g))[0] == 4 for g in group)
poor = s.Matrix([[1, 1], [0, 0]])
assert all((vec(g*poor).T*H*vec(g*poor))[0] == 4 for g in group)
assert s.Matrix.hstack(*[vec(g*poor) for g in group]).rank() == 2
result = dict(status='exact integer/rational computations, no GRH assumption',
              good=cert(I), poor=cert(poor),
              explicit_good_selected_names=['I', 'S', 'T', 'ST'],
              explicit_good_coordinates=[list(map(int, selected.row(i))) for i in range(4)],
              explicit_good_det=-3, explicit_good_gram_det=81,
              exact_norm_squared_per_column=4, total_four_column_cost=16)
out = Path(__file__).with_name('finite_group_rank_results.json')
out.write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
