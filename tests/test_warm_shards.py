#!/usr/bin/env python3
'''figures_data_processing/warm_panels.py: how the warm-up array splits its jobs.

    python tests/test_warm_shards.py

N3000's warm array (32 shards, 8G) lost shards 2, 10, 18, 26 to OUT_OF_MEMORY.
Shard i took jobs[i::32] of a plan whose p3 and episodes jobs iterate the 8 m_F
values innermost, starting at offsets 1010 and 2354 (both 18 mod 32), so every
m_F = 0 job of both kinds landed on the shards 2 mod 8. episodes at m_F = 0
bootstraps every emergence episode of a build pooled (panels.episode_view ->
_boot: an NBOOT x n matrix), and it was never memoised, so warming it computed
and discarded. Checked on a fake 168-build store (scratch test_warm_shards_*):

  the legacy stride, as a negative control: all 168 m_F = 0 p3 jobs on 4 shards;
  shard(): every shard gets several m_F values and at most 3x its fair share of
  m_F = 0; the shards partition the plan; no episodes kind is planned.
'''
import json
import os
import shutil
import sys
import tempfile

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
sys.path[:0] = [os.path.join(REPO, 'figures_data_processing'), REPO]
import compute  # noqa: E402
import sweep  # noqa: E402
import warm_panels as w  # noqa: E402

fails = []


def check(label, ok, detail=''):
    print(f"  [{'ok' if ok else 'FAIL'}] {label}" + (f"  ({detail})" if detail and not ok else ''))
    if not ok:
        fails.append(label)


store = tempfile.mkdtemp(prefix='test_warm_shards_')
try:
    for p in sweep.grid():
        d = os.path.join(store, 'cache', compute.params_key(p))
        os.makedirs(d)
        json.dump({'code': compute.code_hash(), 'params': p}, open(os.path.join(d, 'index.json'), 'w'))
    kinds = [k for k in w.KINDS if k != 'daily']
    ps, jobs = w.plan(store, kinds)
    n = 32
    mf0 = lambda sh: sum(1 for k, q in sh if k == 'p3' and float(q['mf']) == 0.0)
    legacy = [mf0(jobs[i::n]) for i in range(n)]
    check('legacy jobs[i::32]: every m_F = 0 p3 job on shards 2, 10, 18, 26',
          [i for i, c in enumerate(legacy) if c] == [2, 10, 18, 26] and sum(legacy) == len(ps), legacy)
    shards = [w.shard(jobs, i, n) for i in range(n)]
    check('shard(): every shard sees several m_F values',
          all(len({q['mf'] for k, q in sh if k == 'p3'}) >= 4 for sh in shards))
    check('shard(): no shard holds over 3x its share of m_F = 0',
          max(mf0(sh) for sh in shards) <= 3 * len(ps) / n, [mf0(sh) for sh in shards])
    check('shard(): the shards partition the plan', sorted(map(json.dumps, sum(shards, [])))
          == sorted(map(json.dumps, jobs)))
    check('no episodes kind (not memoised: warming it computed and discarded)',
          'episodes' not in w.KINDS and not any(k == 'episodes' for k, _ in jobs))
finally:
    shutil.rmtree(store, ignore_errors=True)
print(f"\n{'FAILED: ' + ', '.join(fails) if fails else 'all passed'}")
sys.exit(1 if fails else 0)
