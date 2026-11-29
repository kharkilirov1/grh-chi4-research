#!/usr/bin/env python3
"""One extra complete-integral double scale after extended_gram_results.json."""
from pathlib import Path
import json
import full_gram_gains as g

p=Path(__file__).resolve().parent
previous=json.loads((p/'extended_gram_results.json').read_text())
assert previous['double_rows'][-1]['N']==1536
row=g.double_row(3072)
step=g.increments([previous['double_rows'][-1],row])[0]
step['k']=9
step['kplus1_gamma']=10*step['gamma']
for field in ('partial_sum_gamma','partial_sum_alpha'):
    step[field] += previous['increments'][-1][field]
result=dict(status='independent double diagnostic, complete integrals; no interval enclosure',
            row=row,increment=step,gram_condition_lower_bound=g.np.pi*3073*6145/24)
(p/'independent_3072_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
