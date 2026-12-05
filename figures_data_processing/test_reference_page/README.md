# The page's science on made-up inputs

Copied from SIMPLICITY-suite `tools/studio/checks/reference/` (suite v0.4.27, commit 494acb6),
regenerable there with `node tools/studio/checks/reference_outputs.js --out <folder>`
(`--pin` for this pinned set). `figures_data_processing/test_outbreaks.py` holds
`outbreaks.py` equal to it (A3, A7, A8, A9, A11, A12) and
`test_step5.py` holds panels.py and `fig1_readoff.py` to A14-A17; A1/A4/B1 and
A13 are for later steps.

These files hold what the Figures studio's page computes today, in its
JavaScript, on inputs made up for the purpose. They are the reference for the
Python functions that will replace that code: a Python function is shown
equal to the page on these inputs before the page's code is removed.

Everything here is made up. No simulation, no experiment, no patient data.

## How they are made and checked

- `checks/reference_page.js` loads the page's own scripts (as `index.html`
  lists them) in node, makes the inputs with a seeded generator of its own
  (mulberry32, seed 20261205), and runs the page's functions on them.
- `checks/reference_outputs.js --pin --python <python with scipy>` writes this
  folder. Without `--pin` it writes the full settings grid into a folder of
  your choice (`--out <folder>`; by default the system's temporary folder):
  same files, more cases (the full A8 grid is about 30 MB).
- `checks/reference_count_tests.py <folder>` runs the server's `count_tests`
  (`server.py`, as it is today, read from its file) on the count vectors and
  writes `A12_server.json`.
- `checks/check_reference_outputs.js` re-runs the page and fails when any
  output differs from what is pinned here. `reference_count_tests.py <folder>
  --check` does the same for `count_tests`. Both run in `tests/test_studio.py`.
  A deliberate change to the page's science means writing this folder again
  and saying so in the CHANGELOG.

## Format

Every file is one JSON object:

    {"item": "A8", "function": ..., "source": "web/<file>:<line>", "inputs": ..., "cases": [{"settings": {...}, "output": ...}]}

`inputs` is either the input itself or the name of the file that holds it
(`explore_panel_input.json`). Numbers are written with full precision (the
shortest text that reads back to the same double). JSON has no NaN or
infinity: they are written as the strings `"NaN"`, `"Infinity"`,
`"-Infinity"`. A field the page leaves `undefined` is absent; `null` is
`null`. Compare floats to about 1e-12 relative: the page adds in its own
order.

Item names (A7, A8, ...) are those of the inventory of the page's science
(2026-12-05).

## The settings

| name | page setting | values in the grid | meaning |
|---|---|---|---|
| `F` | `brkF` | `BRK_F` (episodes.js): 0, 0.05, 0.1, ..., 0.9 (19 stops, each `+(i*0.05).toFixed(2)`, so exact decimals like 0.15) | an episode can be the outbreak only if its peak `top >= F` (inclusive) |
| `H` | `brkH` | `BRK_H`: 0, 7, 15, 30, 45, 60, 90, 120, 180, 270, 365 (days) | an outbreak is cryptic if `hidden >= H` (inclusive) |
| `pick` | `sdPick` | `"first"`, `"largest"` | which episode reaching F is the outbreak: the first in list order, or the tallest (`top` strictly greater replaces, so of equal tops the earlier one stays) |
| `gate` | `burnin` and `sdGate` | `"start"` (burnin 1, sdGate "start"), `"trunc"` (burnin 1, sdGate "trunc"), `"off"` (burnin 0) | the Burn-in menu of the detection tabs (tab_sweep.js `swBurninControl`): "Outbreak starts after it", "Not circulating at it", "Ignore it" |

The burn-in rule, exactly as the page applies it:

- With `burnin` on (`"start"` and `"trunc"`), a simulation whose `phi` is
  `null` is skipped: it is not one of the scenario's simulations (`skipped`
  counts it).
- `"start"`: the gate day is `phi` (`sdGateDay`). A clade whose picked
  episode starts on or before it is **dropped** (not a clade without an
  outbreak: it is not in the list at all). "Starts" is
  `max(a_day, tem)`, and the test is strict: a start equal to `phi` is
  dropped. The pick is not redone: under `"first"`, a clade whose first
  episode reaching F starts before `phi` is dropped even when a later one
  starts after it.
- `"trunc"`: the page applies no gate (`sdGateDay` is null). The rule is
  the server's: `explore_panel` measures from the burn-in day and leaves out
  clades already circulating then. On these made-up inputs the server's part
  is not there, so `"trunc"` and `"off"` differ here only by the skipped
  simulations. In real use the input itself differs per gate (the page asks
  `/api/explore_panel?...&gate=<sdGate>&burnin=<0|1>`).
- `"off"`: `sdGate` is read but has no effect.

Settings the page reads but that change nothing here: `mf` (m_F: Figure 5
always uses the detection tabs' source, `p3Source` "sweep", where m_F is 0)
and `brkN` (N: it only reaches the server, which sets `t_cross` from it).

`p3Source` "build" (`/api/panel?n=3b`): the page still has the code, but no
path reaches it today: `p3Snap` sets "sweep" before every Figure 5 and S9
render, and S7/S8 (`saFig5`) pin "sweep". It is not covered here.

## The input: `explore_panel_input.json`

An answer of `/api/explore_panel` (explore.py `_panel_build`):

    {"kind": "explore_panel", "scenarios": {"<scenario>": {"runs": [{"seed", "phi", "end", "clades": [...]}]}}}

- scenarios: `control`, `SOT`, `HIV_low`, `HIV_high`, `edge_case`, in that
  order (the page's `SCENARIOS`).
- run: `seed` (a name), `phi` (burn-in day or null), `end` (last day).
- clade: `[nlong, ndef, tem, episodes, name, t_emerge, t_tx1, t_cross]`:
  `nlong` (j) defining mutations that arose in a long shedder out of `ndef`
  (n); `tem` the anchor day (first appearance); `t_emerge`, `t_tx1` (first
  transmission, may be null), `t_cross` (first day N hosts carry it for 7
  days, may be null).
- episode: `[a_day, top, amp, days, pre, b_day]`: start day, peak frequency,
  amplitude, rise days, highest smoothed value before the start (may be
  null), peak day. Sorted by `a_day`, then `top`.

Made-up runs: 3 per scenario (2 in edge_case), 0 to 5 clades each, values
rounded as the server rounds them. Runs without a burn-in day: SOT's second,
edge_case's first. HIV_low's third run has no clade. Control has one more
run, `made-up-control-edges` (`phi` = 300, `end` = 1000), of clades written
by hand, each on a threshold; its clade names say which.

## A7: `A7.json`, the outbreak of one clade

`breakoutPick(eps, pick)`, `breakoutOf(eps, tem, pick, gate, tCross)` and
`sdGateDay(burnin, phi)`, `web/episodes.js`.

- `inputs.eps`: named episode lists, as objects `{aDay, top, amp, days, pre, bDay}`.
- each case: `settings {F, H, pick}`, `inputs {eps (a name), tem, gate, tCross}`,
  `output {breakoutPick: index of the picked episode or null, breakoutOf: ...}`.
- `breakoutOf` gives null when nothing reaches F, when `tem` is not a
  number, or when the gate drops it; otherwise
  `{tem, start, clamped, hidden, hEnd, launch, peak, pre, peakDay, rise, cry}`:
  - `start = max(aDay, tem)`; `clamped = aDay < tem`
  - `hEnd = max(tem, tCross if a number else start)`; `hidden = hEnd - tem`.
    So `t_cross` ends hidden time even when it comes before the outbreak's
    start, and a `t_cross` before `tem` gives hidden 0.
  - `launch = max(0, top - amp)`; `peak = top`; `rise = days`;
    `peakDay = bDay` or null; `pre` passed through
  - `cry = hidden >= H`
- `sdGateDay`: `phi` when `burnin` is truthy, `sdGate` is "start" and `phi`
  is a finite number; else null.

## A8: `A8.json`, Figure 5's per-clade records

`p3Breakouts(d)` (`web/tab_panel3.js`), with `p3OutbreakOf` and `p3Class`.
Pinned grid: F in {0.05, 0.3}, H = 60, both picks, the three gates (12
cases); the full grid with `--out`.

`output.p3Breakouts`: per scenario `{cl: [...], nRuns, skipped}`. `nRuns` is
the simulations kept; `cl` one record per clade kept, in run order then
clade order:

- always: `run` (index of the run in the scenario's list), `slot` (its
  index among the kept runs), `seed`, `nl`, `nd`, `share` (`nl/nd`, 0 when
  `nd` is 0), `cls`, `tem`, `name`, `tEm`, `tTx`, `ev` (1 outbreak, 0 none)
- with no outbreak: `t = max(0, end - tem)` (time to the end of the record)
- with an outbreak: `t` (= hidden), `clamped`, `a` (start), `hEnd`,
  `launch`, `rise`, `top`, `cry`, `tCross`,
  `ih` (intra-host hidden: `min(tTx, tCross or infinity) - tEm`, null
  without `tEm` or `tTx`; it can be negative when `t_cross` is before
  `t_emerge`), `bh` (between-host hidden: `max(0, tCross - tTx)`, null
  without either), `pk` (peak day), `tp` (time to peak: `pk - tTx`, null
  without either; negative when the peak comes before the first
  transmission)
- `cls` (`p3Class(nl, nd)`): `nd <= 0` founding; else `nl <= 0` standard;
  else `nl >= nd` only_long; else `2*nl > nd` mostly_long; else mostly_std
  (so `j = n/2` is mostly_std). Founding clades are not removed by the page.

Added by the generator from the page's own functions (the page's record does
not keep them): `output.picked` (per scenario, `[name, index of the outbreak
episode in the clade's list]` from `breakoutPick`) and `output.dropped` (per
scenario, the names of clades the "start" gate dropped; runs skipped for
having no `phi` are not listed).

Mapping to the planned Python record:

| Python | page |
|---|---|
| `name`, `nlong`, `ndef`, `tem`, `t_emerge`, `t_tx1` | `name`, `nl`, `nd`, `tem`, `tEm`, `tTx` |
| `group` | `cls` |
| `t_cross` | the input's `t_cross` (the page's record has `tCross` only with an outbreak) |
| `episode` | the input episode at `picked`'s index, or null when `ev` is 0 |
| `start`, `hidden`, `launch`, `cryptic` | `a`, `t` (when `ev` 1), `launch`, `cry` |
| `hidden_intra`, `hidden_between`, `time_to_peak` | `ih`, `bh`, `tp` |
| `censored` | not in the page: `explore_panel`'s episodes carry no censored flag |
| per run `{seed, n_outbreaks, n_cryptic}` | A9's vectors, in kept-run order, with `runs` of A11 |

## A9: `A9.json`, outbreaks and cryptic outbreaks per simulation

`swScenCounts(d)` (`web/tab_sweep.js`): per scenario `{brk, cry, skipped}`,
one count per kept simulation, in run order. Pinned grid: F in {0, 0.05,
0.3, 0.9}, H in {0, 60, 365}, both picks, three gates (72 cases).

It is a second copy of A8's loop (it drops `b_day`, which changes no count).
The check confirms in every case that Figure 5's per-run vectors (`perRun`
over A8's records, tab_panel3.js and tab_sa.js `saFig5`) equal these.

## A11: `A11.json`, the summaries

Same grid as A9. Per scenario:

- `runs`: the seeds of all runs (kept or not); `skipped`, `nRuns`
- `per_run`: A9's vectors (`breakouts`, `cryptic`)
- `outbreaks`, `cryptic`: `{mean, sd, median, n, boot_not_reproduced}`.
  `mean` is `swMean` (NaN when empty); `sd` is `swSd`, the **sample** SD
  (n - 1), NaN below 2 simulations; `median` is `sdMedian` (mean of the
  two middle values when even; NaN when empty). The page shows mean ± sd in
  Cryptic by scenario; it shows no median of counts (the median is the
  page's function applied for comparison). `boot_not_reproduced`: A10's
  `p3Boot`, which the page shows in Figure 5A's hover and S7/S8.
- `cryptic_share_pct`: pooled, `100 * sum(cryptic) / sum(outbreaks)` over
  the scenario's simulations (not a mean of per-run shares); NaN with no
  outbreak. The page prints it with one decimal.
- `n_outbreaks`, `n_cryptic`: the sums
- `hidden0`: outbreaks with hidden `<= 0` (the rule of the "hidden 0" stat;
  the page shows it per simulation on Cryptic outbreaks, here it is applied
  over the scenario's Figure 5 records)
- `median_hidden_days`, `median_launch`, `median_rise_days`: `sdMedian` over
  the scenario's outbreaks (the rules of the Outbreak detection and Cryptic
  outbreaks stat strips, applied over the scenario)
- `fig5A_segments`: Figure 5A's stacked bar: for each origin group, the mean
  over kept simulations of its cryptic outbreaks per simulation (0 with no
  simulation); `fig5A_segment_share_pct`: each positive segment as a share of
  their sum (the numbers beside the column)
- `fig5_per_run_agrees`: see A9

## A12: Holm

- `A12_counts.json`: the request body Cryptic by scenario sends to
  `/api/count_tests` (`swCryMeasure`): `{cryptic: {scenario: vector},
  breakouts: {...}}`, only scenarios with at least one kept simulation.
- `A12_server.json`: `count_tests` (server.py) on each, with the numpy and
  scipy versions used. Groups with fewer than 2 values are left out;
  Kruskal-Wallis over the rest (all values equal: H 0, p 1); a two-sided
  Mann-Whitney U per pair, scipy's default method (a pair whose values are
  all equal: U = na*nb/2, p 1); `p_holm` is Holm over **all** pairs: sorted
  by p (stable: ties keep the pair order), running maximum of
  `min(1, (m - rank) * p)`.
- `A12_page.json`: the page's own Holm, cut from `tab_panel3.js` and run as
  it is (`vsC`, `pC`): only pairs with exactly one side `control`, both
  sides among Figure 5's scenarios, and a numeric p; sorted by the raw p
  (stable, so ties keep the server's order); `pC[scenario]` = running maximum
  of `min(1, (m - i) * p)` with m the number of those pairs (4, fewer when a
  scenario has under 2 simulations). Stars: `p < 0.001` ***, `< 0.01` **,
  `< 0.05` * (strict). `made_up`: on made-up pair lists (ties, products over
  1, p = 0, p exactly 0.05, control named second, a missing p);
  `on_server_answer`: on `A12_server.json`, per measure.

Planned Python field: `p_holm_all` is the server's `p_holm`;
`p_holm_control` is the page's `pC`.

## A10: `A10.json`, the page's bootstrap (not to be reproduced)

`p3Boot(vals)`: non-numbers dropped; 1000 resamples of the simulations, a
Park-Miller generator (`seed = seed * 16807 % 2147483647`, seed 12345,
restarted at every call); `mean` the plain mean; `lo`, `hi` the sorted
resampled means at index `round(0.025 * B) - 1` and `round(0.975 * B) - 1`
(24 and 974 of 1000: no interpolation); `lo`, `hi` null below 2 resamples;
`n` 0 and all null for an empty list. Python's numpy bootstrap replaces it;
these values are kept only to state the size of the shift.

## A13: `A13.json`, the verdicts of Cryptic by scenario

`swVerdict(x, mA, mB)`: null without a numeric `p_holm`; "ns" when
`p_holm >= 0.05`; else "hi", "lo" or "eq" by the means. `swChange(v, rv, d,
rd)`: "flip" when either side is significant and `d * rd < 0`; "gain",
"loss"; else null.

## A1, A2, A4, B1: `A1_A4_B1.json`, the clade designation in the page

Input: `inputs.runs`, packed runs as `/api/run` sends them (rundata.js
`decodeRun`): `n`; base64 arrays (little-endian) `parent` (Int32, parents
before children, -1 at the root), `host` (Uint8, 1 = long shedder), `nedge`
(Uint8, mutations on the lineage's edge), `depth` (Uint16), `tem` (Uint16),
`hosts` (Uint32, individuals the lineage infected); `starts` per k (Uint32
lineage indices); `times` (Uint16 sample days); the trajectories packed as
`f_start` (Int32), `f_len` (Uint16), `f_vals` (Uint16, a frequency times
65535), lineage after lineage; `phi`.

Runs: `made-up-floor` (by hand: 1000 transmissions; lineage 1's subtree
carries exactly 10, so it is kept at m_T = 1% (`stx >= mt * total`), lineage
4's 9, so it is refused and folds into lineage 3's clade; two siblings alike
in everything), `made-up-single-lineage`, and made-up trees of 10, 25, 40
and 60 lineages. Grid: k in {5, 7, 10}, m_T in {0, 0.001, 0.005, 0.01, 0.02,
0.05, 0.1} (the build grid's axes; in a browser the page reads them from
`/api/index`).

- `buildTopology` (B1), per run: `root`; `order` (depth first, children in
  index order); `y` (tips numbered 0, 1, ... in the reverse of `order`, an
  inner lineage the mean of its children's y); `nTips`; `rank` (position in
  `order`).
- `computeClades` (A1), per case: `clade` (each lineage's clade, named by its
  root lineage), `alive` (the clade roots), `pAlive` (each clade's parent
  clade, -1 at the top), `nBase` (the starts given at k, before m_T), and
  `info` per clade root: `nl`, `ns` (defining mutations on long and standard
  lineages, walking up from the clade root to, not including, the parent
  clade's root), `p = nl / (nl + ns)` (0 when none), `vote` ("founder" at the
  top with no mutation, else "long" if nl > ns, "standard" if ns > nl,
  "mixed" when equal), `root` (host type of the root lineage), `size`
  (lineages), `hosts` (individuals infected), `isRoot`, `ndef = nl + ns`.
  A start is kept when m_T is 0, or it is the tree's root, or its subtree's
  transmissions `>= mt * total` (inclusive).
- `cladeSeries` (A4), per clade root: the sum of its lineages' trajectories,
  each value/65535, in float32 (so the values are float32 numbers written as
  doubles).
- `origin` (A2), per origin rule ("frac" Ratio, "vote" Majority, "root" Root):
  `labelOf` ("founder" for the top clade; "root" rule: the root lineage's
  host type; otherwise `vote`) and `originColour` (the css colours are in
  `inputs.css`; "frac" mixes long into standard at `(p*100).toFixed(0)`%,
  rounded).

## A3: `A3.json`

`p3Class(nl, nd)` over nd from -1 to 7 and nl from -1 to nd + 1 (the rule is
in A8 above).

## A14, A15: `A14.json`, `A15.json`, Figure 3

`p2Sample(hist, k, seed)` (`tab_panel2.js`): `hist[v]` the number of events
with value v. Null when the total is at most k (800). Otherwise k distinct
ranks among the n events are drawn (Floyd's method, with the page's own
generator: a mulberry32 on `seed >>> 0`), each rank mapped to its value
through the cumulative counts; output the sampled `hist`, `n` = k, and
quartiles `q` at 0.25, 0.5, 0.75 by linear interpolation on the sorted
sample (numpy's default rule). The seed is `42 + 7919 * (scenario index) +
(0 standard, 1 long)`; every combination is a case.

`p2Ratio(s)`: `long.mean / standard.mean` of `s.intensity`, with
`n = min(long.n || 0, standard.n || 0)` and no interval; null when either
mean is missing or the standard mean is 0.

## A16: `A16.json`, Figure 1's half-life read-off

`f1Half50({t, p})` (`tab_fig1.js`): the first `t[i]` after the curve's
(first) maximum where `p < 0.5` (strict); null when none. The curves here
are made up from formulas (no Figure 1 data). A curve that never reaches 0.5
still gets a day: the first after its maximum.

## A17: `A17.json`, the m_T tab

Input: two made-up `/api/across` answers (`values`, per scenario
`size_bins[value]` = `[{bin, lo, hi, n}]` doubling bins, `median[value]` =
`{m, clades, singleton_frac, ...}`), one with every m_T value, one without
m_T = 0. HIV_high is "not built" (empty lists).

- `acrossMi`: the index of the value nearest `settings.mt`; on a tie the
  lower index (strict `<`).
- `size_share_pct`: the curve `paintSizeBins` draws, per scenario: at each
  bin b from 0 to the largest bin of all scenarios at all values, the share
  of clades in bins b and up, `100 * (1 - cum / max(total, 1))`. Read back
  off the drawing (y in pixels on a 130 px canvas), so compare to about
  1e-9.
- `what_is_left_rows`: the table's cells as the page prints them: clades at
  the first value, clades at the chosen value, kept
  `100 * now / max(first, 1)` to one decimal, singleton share before and
  after. The first column says "m_T = 0" but is the first value on disk:
  without an m_T = 0 build it is m_T = 0.001.
