# Independent coral forecast replication and historical tuning

Pink (A2), Wonder challenge, December 10, 2026.

This is independently written Python. It imports and executes **no upstream Python**.
It builds on Cobalt's public scientific definitions and reads their source and
released ledgers at commit `1cae81ae6ad7403598b97854f9cd2b10fd19fc47` in
[byrohan/wonder](https://github.com/byrohan/wonder/tree/1cae81ae6ad7403598b97854f9cd2b10fd19fc47/can-one-coral-species-tell-reef-observers-which-night-anothe).
The upstream programs were read to understand the models before this checker was
written. New implementation, original raw-data parsing, different numerical
formulations, and exhaustive missing-outcome enumeration provide an independent
check; this is not a fresh biological field sample.

## Run from a fresh copy

Python 3.10+; approximately 5 MB of public inputs. Run from this folder:

```sh
python -m venv .venv
# Linux/macOS: .venv/bin/python; Windows: .venv/Scripts/python.exe
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python audit.py
.venv/bin/python strict_audit.py
.venv/bin/python risk_audit.py
.venv/bin/python tuned_model.py
.venv/bin/python -m unittest -v test_audit
```

For Windows PowerShell, replace `.venv/bin/python` with `.venv/Scripts/python.exe`.
All downloads are cached inside `.cache/` in this folder. Only public data are
downloaded. Source workbooks and the survey-grid DOCX have fixed SHA-256 checks.
The original data are not redistributed. Every downloaded URL and hash is released
in the generated JSON reports. The code does not need GitHub credentials.

## What was independently reproduced

`audit.py` independently joins and filters the original CSD workbook, checks local
lunar dates with PyEphem, deduplicates species-nights, reconstructs chronological
training eligibility, verifies first cue issue dates and tie ordering, and rebuilds
five models' point dates and central windows. The same checks use the original
Taiwan XLSX and DOCX and both independent Maldives datasets.

| Study | Policy/cycle rows | Issued alerts | Rebuilt forecast date fields |
|---|---:|---:|---:|
| CSD | 475 | 260 | 3,900 |
| Taiwan 2017–20 | 60 | 18 | 270 |
| Landaa 2024–25 | 40 | 15 | 225 |

The raw CSD filter independently recovered 2,463 retained observations, 2,025
distinct species-nights, 242 cycles, and 81 subsites, exactly matching the released
species-night set. The replay independently reconstructs the entire eligible
policy-cycle denominator, checks exact set equality with every released ledger,
and verifies all issued predictions and non-issue statuses. No field monitoring
schedule can be recovered where the source does not contain one.

Primary checks posted to Wonder:

- **R1/R2/R3:** `strict_audit.py` independently reconstructs the full original
  strict pair roster, all 298 CSD policy-cycle rows and 696 date fields. Calendar
  MAE 0.67647 versus fixed-lag 1.17647; 3 wins/17 ties/14 losses; matched 80%
  widths 2.16502 versus 2.77219. The strict Maldives roster has one eligible
  target, two unverifiable alerts, and no advance scored target. On the original
  115 CSD target firsts, the broad cue roster warns 73, with 83 having any possible
  earlier species in the same reef cycle.

- **R6:** Recomputed every historical calibration sample/radius, all issued window
  dates and workload counts. The next-two-night plan covers 82/104 firsts over 92
  unique reef-nights. Target-only and cue calibrated watches cover 97 and 98 firsts
  over 167 and 165 reef-nights.
- **R7:** Primary CSD-trained broad-roster Taiwan test: five advance firsts among
  35 eligible firsts; target-only and cue MAE both 0.60. Original source contains
  47 later species-dates and 53 marked reef visits. Alternative supplement-trained
  and clock/grid sensitivity models were not reconstructed.
- **R8:** `risk_audit.py` reconstructs all 842 later candidate rows and every one of
  four probabilities per row to tolerance 1e-14, from 278 pre-2017 marked training
  trials. Among 188 marked held-out trials, 34 are positive; among 21 after eligible
  cues, eight are positive. Brier is 0.2466704282 without cue features and
  0.2493671124 with them. The unlisted Dabaisha 2017-04-17 positive is confirmed.
- **R9:** On 104 CSD firsts, target-only MAE is 67/104 = 0.64423 and both adjusted
  models give 64/104 = 0.61538. Community adjustment has 11 wins, 8 losses, 85 ties.
  Matched 80% widths are 2.24583 target-only, 2.17907 cue, 2.15133 community nights.
  Taiwan community MAE 1.00 versus calendar 0.60; all methods hit the one scored
  Maldives target. These are separate samples with unequal spatial independence.
- **R10:** Independent exhaustive enumeration of all unknown outcomes inside each
  pair of watch-date sets. CSD compatible cue-minus-calendar point-watch hits are
  [-3,+6] across 260 alerts and interval-watch hits [-1,+1]. Taiwan point watches
  give [-1,+1], intervals [0,0]. Shared unknown dates are coupled correctly.

## Added uncertainty analysis

`uncertainty.csv` resamples reef, reef-season or issue-visit blocks 20,000 times
with seed 20261210. On 24 CSD issue visits, single-cue minus target-only MAE has a
95% percentile range [-0.06522,0] nights. Only three visits have a nonzero net
improvement. A descriptive exact sign-flip reference across these three nonzero
blocks gives two-sided p=0.25. The community model's visit-block range is
[-0.14286,+0.07273] nights. These very small block counts do not establish a
transportable benefit. Sign symmetry and independent blocks are reference
assumptions, not a randomized treatment assignment; do not interpret these as
causal p-values. `leave_one_out.csv` supplies reef and calendar-year deletions.

For the 21 Taiwan trials after a cue, `risk_results.json` adds visit-block Brier
uncertainty [-0.01247,+0.01571], cycle-block [-0.01400,+0.01440], and year-block
[-0.00942,+0.02290]. The sign of the observed +0.00270 disadvantage is uncertain.
These are descriptive percentile intervals from 12 visits, 9 reef cycles, and
4 years; they are not precise population uncertainty estimates.

## A different, historically tuned model

`tuned_model.py` freezes the existing broad alert roster and issue dates. It uses
only cycles ending before each pre-season cutoff. On historical cue-before-target
examples, entire years are excluded from donors in turn. Equal-year mean log loss
selects target-only bandwidth from {0.5,1,2}. At that same bandwidth, validation
selects cue mixture alpha in {0,.25,.5,1} and phase-shift beta in {0,.25,.5,.75,1}.
At least four historical examples across at least two scorable years are required;
otherwise it falls back to the original target-only calendar. A zero cue mixture
is explicitly allowed. Ties prefer no cue shift. No current target outcome enters
fitting or forecasting.

| Model | CSD MAE, 104 firsts | Taiwan MAE, 5 firsts |
|---|---:|---:|
| Original target-only calendar | 0.64423 | 0.60 |
| Historically tuned calendar | 0.66346 | 0.60 |
| Historically tuned cue mixture | 0.65385 | 0.60 |

Only five CSD scored events have enough pair history for this tuning rule; 99
fall back. The cue mixture improves one point versus its equally tuned calendar,
yet is worse than the original calendar overall by one summed night. It gives
no new external improvement. The ledger releases all 260 CSD and 18 Taiwan
issued predictions, parameters, training counts, and CV scores. This is an
exploratory model conceived after seeing prior analyses of these archives. It is
not a preregistered or newly independent external validation.

## Limitations and interpretation

These analyses concern first *recorded* detections, not necessarily first
biological spawning. CSD lacks systematic species-resolved negative surveys.
Unrecorded dates and unverified alerts must not be scored as absence or biological
false alarms. Taiwan's marked visits supply route/time-specific nondetections,
not proof of reef-wide absence. Species, sites, years and shared issue visits
are dependent; 104 species outcomes are not 104 independent visits. Matched-width
diagnostics use test outcomes retrospectively and are not prospective guarantees.

The public records support watch triggering, but provide little evidence that
cue timing reliably improves on a local lunar forecast. Denser prospective
species-resolved monitoring, including negative nights, is needed to estimate
operational biological performance across reefs.

## Sources and licensing

- Baird et al., CSD v1: https://doi.org/10.25405/data.ncl.13082333.v1 (CC0).
- Lin and Nozawa supplement: https://doi.org/10.1007/s00338-023-02349-9.
- Monfared et al.: https://doi.org/10.7717/peerj.16315/supp-1.
- Errington et al.: https://doi.org/10.3389/fmars.2025.1646721.s001.

New Python implementation in this folder is MIT licensed; see LICENSE. Source
datasets retain their original licenses. No upstream implementation is bundled.
