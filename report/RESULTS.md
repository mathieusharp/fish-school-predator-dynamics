# Results for the reports

Shared material for writing the reports (issue #7): what we reproduce of the paper, setup for the Methods, numbers to quote, figure captions, comparison with the paper and points for the Discussion. Every number below comes from `report/data/` and is printed again by `python3 -m scripts.report_figures` (see [Reproduce](#reproduce)). An independent audit of the code, the data and this file against the paper was made on 2026-11-10; its findings are included below.

- `figures/`: figures for Overleaf. Upload the PDF version (vector); the PNG is for quick viewing.
- `data/sweep_control.jsonl`: the 680 runs of the alignment sweep, one JSON line per run.
- `data/sweep_summary.csv`: one line per alignment strength (means, errors, χ, R_esc, distances).
- `data/versions.txt`: Python packages and commits used.

Paper: Klamser & Romanczuk (2021), PLoS Comput Biol 17(3): e1008832, "the paper" below. "S1 Text" and "Table S1" are its supporting information.

## What we reproduce

**Wording for the report.** The paper has two parts. (1) Fig 2: for the group, the capture rate is lowest at the order–disorder transition (the "group optimum"). (2) Figs 3–4: under evolution, individuals do not stay there; they evolve far into the ordered phase, so criticality is optimal for the group but not evolutionarily stable. That second part is the paper's main conclusion. We reproduce the first part only, so write "we reproduce the group optimum of Fig 2", not "the main result". The second part must still be presented in the Introduction / literature review.

**Fig 2 of the paper is four colour maps** over the angular noise D (0 to 1) and the alignment strength μ_alg (0 to 1.6), 40 runs per point. We reproduce the **vertical slice at D = 0.5** (the dashed line of Fig 2A), over the same μ_alg range.

| Result of the paper | Status | Needed for report 1 |
|---|---|---|
| Fig 2A, polarization Φ | D = 0.5 slice reproduced (`figures/sweep.pdf` A) | yes, done |
| Fig 2B inset, susceptibility χ | D = 0.5 slice reproduced (B) | yes, done |
| Fig 2B main panel, information transfer (correlation of velocity fluctuations between neighbours) | not done | nice to have (equilibration only, about 1 h of computation) |
| Fig 2C, capture rate γc | D = 0.5 slice reproduced, same shape, level about 1.8 × higher (C) | yes, done |
| Fig 2C inset, inter-individual distance IID and its correlation with γc | D = 0.5 slice reproduced (E, F) | yes, done |
| Fig 2D, escape ratio R_esc, with a non-fleeing control school | D = 0.5 slice, partly: noisy, lower than the paper in the ordered phase (C, D) | yes, done with caveats |
| Fig 2D inset, γc,NF − γc | not plotted, computable from the data (`sweep_summary.csv`) | nice to have |
| Fig 1, model sketch | not made; `figures/snapshots.pdf` shows the school in the three phases | nice to have |
| Figs 3–4, evolution of the alignment strength (ESS far above the transition, self-sorting, effect of the flee strength) | not done | not to reproduce, but to describe in the literature review |
| S1–S6 Figs (forces, fitness gradients, robustness checks) | not done | no |
| Python model checked against the original C++ code (issue #1) | done: full sweep with Table S1 parameters, `data/cpp_sweep.jsonl`, green curves of `figures/sweep.pdf` (see [Validation against the C++ code](#validation-against-the-c-code)) | yes, done |
| Literature review and planned approach (required by the assignment) | not in the repository | yes (Introduction) |

## Setup (for the Methods)

### Model as implemented

We reimplement in Python the published C++ code (https://github.com/PaPeK/PredatorPrey), with its default options, rather than the equations as printed in the paper. Where the two differ, the code is what produced the paper's figures (its transition is where the paper's Fig 2A puts it). **Describe the model as implemented, not by copying the paper's equations**:

- **Prey**: 2D, constant speed v_0, heading turned by social forces, flee force and angular noise (Euler–Maruyama integration, time step dt). Social interactions with the Voronoi neighbours, from a Delaunay triangulation that includes the predator: distance regulation (repulsion below r_d, attraction above) and alignment.
- **Neighbour counter (issue #2)**: the social forces are divided by a counter that is increased for only one of the two prey of each Voronoi edge, so by about half the number of neighbours, whereas Eqs S2–S3 of S1 Text divide by the number of neighbours |N_i|. The social forces are thus about twice those of the printed equations. The option `cpp_neighbour_count=False` gives the paper's version; its effect on the results has not been measured.
- **Individual alignment strengths**: drawn around μ_alg with spread 0.075 (C++ `pava_sig`; same value as the mutation strength σ_m of Table S1, but the paper does not say whether Fig 2 used a spread), then rounded to 0.1 (C++ `discretize = 1`). At μ_alg = 0 a few prey get 0.1 or 0.2.
- **Initial condition**: prey on concentric circles, all with the same heading (C++ IC = 3), then 200 time units of equilibration without predator. Equilibration is restarted (up to 3 times) if the largest cluster (prey closer than 6 are in the same cluster) holds less than 90 % of the prey; here it always held all 400.
- **Predator**: appears 4.5 away from the attacked cluster, at a random angle centred on the back of the school, ± 3 rad, so from almost any direction. It moves at constant speed v_p in two states: it first heads for the centre of the cluster; once prey are within 3 r_catch = 9 in front of it, it hunts, heading for the mean position of its frontal Voronoi neighbours weighted by their catch probability. The pursuit force has a fixed size μ_p, whereas Eq S10 makes it proportional to the catch probabilities.
- **Captures**: a frontal Voronoi neighbour at distance r < r_catch is caught during dt with probability (r_catch − r)/r_catch · γ_a · dt divided by the number of neighbours **within r_catch**; Eq S7 divides by the number of all frontal neighbours. The audit tested the paper's version on 4 runs: 5–8 % fewer expected captures, so this does not explain the difference in level with the paper. Caught prey are removed (the paper does not say).
- **Control school** (as in the paper, Fig 2D): a copy of the school and of the predator when the predator appears, attacked with μ_flee = 0. Its prey still have the predator as a Voronoi neighbour; they just do not flee. It has its own random stream, so the attacked school is identical with or without it (the C++ code shares one stream between both).

### Parameters

Table S1 of the paper, with their name in `predprey/params.py`:

| Parameter | Paper | Value | Code |
|---|---|---|---|
| angular noise | D | 0.5 | `Dphi` |
| alignment strength | μ_alg | 0 to 1.6, step 0.1 (swept) | `alg_strength` |
| distance strength | μ_d | 2 | `rep_strength` |
| distance steepness | m_d | 2 | `rep_steepness = -2` (sign convention of the C++ code) |
| preferred distance | r_d | 1 | `rep_range` |
| prey speed | v_0 | 1 | `speed0` |
| flee strength | μ_flee | 4 (0 for the control school) | `flee_strength` |
| predator speed | v_p | 2 | `pred_speed` |
| pursuit strength | μ_p | 2 | `pred_strength` |
| attack rate | γ_a | 1/3 | `kill_rate` |
| catch radius | r_catch | 3 | `kill_range` |
| number of prey | N | 400 | `N` |
| time step | dt | 0.02 | `dt` |
| equilibration time | T_eq | 200 | `pred_time` |
| attack time | T_simu | 120 | `attack_time` |

### Protocol and measures

- 17 alignment strengths × 40 runs = 680 runs (the paper also uses N_s = 40 runs per point). Run i of every alignment strength uses seed i.
- Measured **once, when the predator appears**, on the attacked cluster: polarization Φ = |mean heading|, inter-individual distance IID (distance between prey averaged over all pairs, as in the paper's Methods) and mean nearest-neighbour distance.
- Capture rate γc = captures / T_simu, as in the paper ("number of prey captured per time unit"); γc,NF for the control school.
- Susceptibility χ = βN (⟨Φ²⟩ − ⟨Φ⟩²) over the 40 runs, with β = 1/(D v_0) = 2 (Eq S44d of S1 Text, derived there for the polarization vector; we use its norm Φ). The transition is placed at its maximum.
- Escape ratio R_esc = 1 − γc / γc,NF (paper, Methods), from the mean capture rates at each alignment strength. Error: bootstrap over runs (2000 resamples), each run kept with its control.
- Errors: γc and γc,NF ± standard error over runs; Φ and distances ± standard deviation over runs.
- Run time: about 3 h on 8 cores for the sweep, plus about 1 h to add the IID (`scripts/add_iid.py`, which runs the equilibration again with the same seeds and checks that it finds the same schools).

## Results (numbers to quote)

- **Transition**: χ peaks at μ_alg = 0.8. Φ goes from 0.05 (μ_alg = 0) to 0.83 (μ_alg = 1.6), and from 0.27 to 0.50 between 0.8 and 0.9.
- **Capture rate**: lowest at μ_alg = 0.8 (γc = 0.143 ± 0.006), the maximum of χ.
- **Uncertainty on these locations** (bootstrap over runs): the maximum of χ falls at 0.8 in 47 % of resamples, 0.9 in 33 %, 1.0 in 20 %; the minimum of γc at 0.8 in 52 %, 0.7 in 24 %, 0.6 in 15 %, 0.9–1.0 in 8 %. A parabola fitted to the mean γc has its vertex at 0.80. So write "both lie within about 0.7–1.0", not "exactly at the same value".

| Phase | μ_alg | γc | γc,NF | R_esc | IID | nearest-neighbour distance |
|---|---|---|---|---|---|---|
| disordered | 0 – 0.2 | 0.172 | 0.181 | 0.05 | 12.4 | 0.73 |
| transition | 0.6 – 0.8 | **0.146** | 0.173 | 0.16 | 14.5 | 0.78 |
| ordered | 1.4 – 1.6 | 0.171 | 0.194 | 0.12 | 10.6 | 0.67 |

(120 runs per phase, pooled.)

- **15 % fewer captures at the transition** than in the disordered phase (Welch t-test, t = −5.3, p = 3·10⁻⁷) and than in the ordered phase (15 % fewer, t = −4.8, p = 3·10⁻⁶). The window 0.6–0.8 was chosen around our minimum; centred on the paper's transition instead (0.8–1.0), the result holds: 13 % fewer than in disorder (p = 4·10⁻⁶) and in order (p = 3·10⁻⁵).
- **Fleeing helps**: over all runs, γc = 0.163 against γc,NF = 0.183 for the control school, R_esc = 0.11 (paired t-test, p = 3·10⁻¹⁸).
- **Part of the dip is there without fleeing.** The control school is lowest at μ_alg = 0.9 (γc,NF = 0.170). Over 0.6–0.9 it is 11 % below the ordered phase (p = 5·10⁻⁵) but only 4 % below the disordered phase (p = 0.1, not significant). So on the ordered side the dip comes mostly from the structure of the school (it is there without fleeing), on the disordered side mostly from fleeing. This agrees with the paper, which attributes the optimum mainly to the spatial structure of the school.
- **Escape ratio**: about 0.01–0.03 at μ_alg = 0 – 0.1, 0.07–0.11 at 0.2–0.4, 0.10–0.18 from 0.6 to 1.5, 0.07 at 1.6. Point errors are 0.04–0.05 for values around 0.1, so the shape is uncertain. A weighted straight-line fit gives a mild increase over 0–1.6 (slope 0.054 ± 0.022) and no trend above 0.6 (slope −0.054 ± 0.045). No peak at the transition.
- **Structure**: the school is most spread out near the transition. The IID rises from 12.3 at μ_alg = 0 to a maximum of 15.3 at 0.9, then falls to 10.2 at 1.6 (ordered schools are the most compact). It also varies most between runs there (s.d. 4.1 at 0.9, against 0.3 at 0). The nearest-neighbour distance is largest at μ_alg = 0.7 – 0.8 (0.79, against 0.72 in disorder and 0.66 in order).
- **Correlation with γc** (Pearson): for the IID, R = −0.80 over the 17 means, −0.12 over the 680 runs, 0.01 on average within one alignment strength. For the nearest-neighbour distance: R = −0.70 over the 17 means, −0.11 over the 680 runs. Both are associations **across alignment strengths only**: at a fixed alignment strength, the correlation is about 0. Do not present them as a run-by-run effect.

### Validation against the C++ code

Same sweep as ours, run with the original code (`scripts/run_cpp.py --table-s1`, 17 alignment strengths × 40 runs, 2026-11-11); compared with `python3 -m scripts.validate_cpp` (Welch test per alignment strength).

- **Polarization**: differs at p < 0.05 at 1 of the 17 alignment strengths (0.9, p = 0.03), as expected by chance. χ peaks at 0.9 for C++ (bootstrap: 0.8–0.9 in 94 % of resamples) and 0.8 for Python.
- **Capture rate**: same mean over all runs, 0.161 (C++) against 0.163 (Python), p = 0.42. 4 of 17 points at p < 0.05 (0.5, 0.6, 0.7, 1.6), none after Bonferroni correction (p < 0.003). Python is lower than C++ at 0.6–0.7 (about 0.02, 2.5 s.e.) with the same polarization there.
- **Dip in the C++ code alone**: lowest at 0.8–1.0 (0.147–0.149). Over 0.8–1.0 it is 13 % below the disordered phase (p = 1·10⁻⁶) and 7 % below the ordered phase (p = 0.02); Python gives 13 % and 13 % over the same window. A low C++ point at 1.6 (0.150) makes the ordered side shallower. The window 0.6–0.8 used above shows no significant dip in C++: the report uses 0.8–1.0.
- So the published code reproduces the group optimum and the level of γc of our model (about 1.8 × the paper's Fig 2C).

### Figure captions (drafts)

**`figures/snapshots.pdf`**: School of 400 prey when the predator (red) appears, after an equilibration of 200 time units, in one run of each phase: disordered (A, μ_alg = 0.2), transition (B, μ_alg = 0.8) and ordered (C, μ_alg = 1.6). Arrows give the heading of each prey; Φ is the polarization of that run (the mean over 40 runs at μ_alg = 0.8 is 0.27). Same seed and same scale in the three panels.

**`figures/sweep.pdf`**: Order transition and predation against the alignment strength μ_alg (N = 400, D = 0.5, parameters of Table S1, 40 runs per point). (A) Polarization Φ when the predator appears (± s.d.). (B) Susceptibility χ. (C) Capture rate of the fleeing school γc and of its non-fleeing control γc,NF (± s.e.; the y-axis does not start at 0). (D) Escape ratio R_esc = 1 − γc/γc,NF (± bootstrap s.e.). (E) Inter-individual distance IID (mean distance over all pairs of prey) when the predator appears (± s.d.). (F) Mean capture rate against mean IID, one point per alignment strength. Dash-dotted line: maximum of χ (μ_alg = 0.8); dotted line: transition given in the paper's text (μ_alg ≈ 0.9).

## Comparison with the paper

Values "read off Fig 2" were read by the audit from the colour maps along D ≈ 0.45–0.53; they are approximate. Check them by eye on the paper's Fig 2 before quoting them.

| | Paper (D = 0.5 slice of Fig 2) | Ours | |
|---|---|---|---|
| Order transition | ≈ 0.9 in the text (evolution section, at D = 0.5); ≈ 0.84 read off Fig 2A; 0.83 in a comment of the C++ code (`RunSingle.py`) | χ max at 0.8 (grid step 0.1, bootstrap 0.8–1.0) | agrees |
| Minimum of γc at the transition | "distinct minimum at the critical point"; read off Fig 2C: 0.098 at μ_alg = 0, 0.086 at 0.8, 0.093–0.095 at 1.4–1.6 | at 0.8 (0.7–1.0 with the bootstrap) | **reproduced** |
| Depth of the dip | about 9–11 % below disorder, 6–8 % below order (read off Fig 2C) | 15 % below both | deeper in ours |
| Level of γc | 0.086–0.098 along the slice | 0.143–0.177 | **about 1.8 × higher** (ratio 1.65–1.88 point by point); our 17 means correlate with the paper's slice at r = 0.82 |
| R_esc (Fig 2D) | "no peak at the transition but a continuous increase with alignment strength", maximum "in the strongly ordered region"; read off Fig 2D: about 0.06–0.07 in disorder, 0.13–0.15 at 0.8–0.9, 0.17–0.20 for μ_alg ≥ 1 | about 0 to 0.10 in disorder, 0.10–0.18 above 0.6, 0.12 in the ordered phase (1.4–1.6) | no peak, as in the paper; **lower than the paper in the ordered phase** (about 3 s.e.) and no clear increase above 0.6 |
| Structure vs γc (inset Fig 2C) | IID, R = −0.69 (written C(γc, IID) in the text), probably over the whole (μ_alg, D) map | IID, R = −0.80 over the 17 means of the slice | **reproduced** in sign and size (more spread out school, fewer captures), but over one slice only |
| Information transfer (Fig 2B) | peaks at the transition | not computed | |

## Points for the Discussion

- **Level of the capture rate.** Our γc is about 1.8 times that of Fig 2C, with the same shape. The full C++ sweep with the Table S1 parameters gives the same mean level as ours (0.161 against 0.163, see [Validation against the C++ code](#validation-against-the-c-code)), so the gap is between the published code and the paper's figure, not in our reimplementation. Possible causes: how γc is counted in the paper (the attack rate "also accounts for handling time"; removal of caught prey not stated); the different normalisation of Eq S7 explains only 5–8 %. A normalisation by 200 instead of 120 time units would give a ratio of 1.67, close to ours, but this is a guess we cannot test.
- **Escape ratio.** Lower than the paper in the ordered phase, and noisy (errors of about 0.05 on values of about 0.1). 40 runs per point are enough for γc but not for the shape of R_esc.
- **Inset of Fig 2C.** The IID anticorrelates with γc across alignment strengths (R = −0.80; paper −0.69), but not within one alignment strength (R ≈ 0): schools are more spread out near the transition and are caught less there, but at a given alignment strength a more spread out school is not caught less. The association may come from a common cause (the alignment strength) rather than from the structure itself; the paper does not say whether its correlation holds within one parameter point. The paper's R = −0.69 is probably computed over its whole (μ_alg, D) map; ours is over one slice, so the values are not strictly comparable.
- **One slice of the phase diagram.** We only test D = 0.5.
- **Model as implemented vs paper equations.** Neighbour counter, target selection, pursuit force, two-state predator (see Setup): we follow the C++ code, which produced the paper's figures. The neighbour counter roughly doubles the social forces compared with the printed equations.
- **One measurement per run.** Φ and the distances are measured once, when the predator appears, after 200 time units from an ordered start. Near the transition the school may not have fully relaxed (critical slowing down, discussed in S1 Text, Sec. V.2). χ from 40 single snapshots has a relative error of about 25 %.
- **Choice of windows.** The transition window 0.6–0.8 was chosen after seeing the data; the result holds for a window centred on the paper's transition (see Results), which is the one used in the report (0.8–1.0) because it also holds for the C++ code.

## Reproduce

From the repository root, with the package installed (README):

```bash
python3 -m scripts.sweep_alignment report/data/sweep_control.jsonl 0:1.6:0.1 40   # about 3 h on 8 cores
python3 -m scripts.report_figures --snapshots   # figures, sweep_summary.csv and the numbers above (about 1 min)
python3 -m scripts.run_cpp local/PredatorPrey report/data/cpp_sweep.jsonl 0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.1,1.2,1.3,1.4,1.5,1.6 40 --table-s1   # C++ sweep, about 45 min on 8 cores
python3 -m scripts.validate_cpp     # Welch tests against the C++ code
```

The sweep in `data/` was made at commit c3addae and the IID added by `scripts/add_iid.py` (`data/versions.txt`); a new sweep records the IID directly. Without `--snapshots`, `report_figures` only redraws the sweep figure.

The animation of the README (`docs/run.gif`) uses the default parameters of the C++ code (attack 60, γ_a = 1, μ_alg = 2), not those of Table S1: say so if it is shown.

## Report 2 (in progress): 3D

Same protocol as the 2D sweep (Table S1, D = 0.5, control school), in 3D: `data/sweep_3d.jsonl`, 40 runs for each μ_alg from 0 to 4 by 0.25 (`python3 -m scripts.sweep_alignment OUT.jsonl 0:4:0.25 40 3`); figure `figures/sweep_3d.png` (`python3 -m scripts.plot_sweep data/sweep_3d.jsonl figures/sweep_3d.png`). The first 340 runs (seeds 0–19) were made with the simulation code of 5b09b19 and have no `commit` field; the others record theirs. Both versions give bit-identical runs (checked for d66e1fc and c328049).

- **Transition further right in 3D:** susceptibility maximum at μ_alg = 1.75 (2D: 0.9); polarization from 0.05 to 0.81. **Cause, measured (#2):** the C++ counter used in 2D is increased for only one end of each Voronoi edge, while the force acts on both ends, so the social forces (alignment included) are exactly doubled; in 3D the full neighbour count is used (the paper's version) and they are not. Equilibrated school of 400 prey, mean over 2 seeds, same values after 25 and 50 time units of equilibration:

  | | Voronoi neighbours | divisor | inflation |
  |---|---|---|---|
  | 2D, μ_alg 0.9 | 5.9 | 2.95 | 2.00 × |
  | 3D, μ_alg 1.75 | 14.1 | 14.10 | 1.00 × |

  The 3D transition is then expected at about twice the 2D one: 0.9 × 2 = 1.8, against 1.75 measured. **It is therefore not an effect of the third dimension.** When a 2D and a 3D curve are compared, the 2D alignment is effectively doubled: compare at 2 μ_alg. The 2D rule is kept on purpose, it is what validates the reimplementation against the C++ code and all 2D sweeps use it.
- **Group optimum still there, shallower:** capture rate 0.107 at the transition (μ_alg 1.75–2.25, pooled) against 0.118 on the disordered side (0–0.5; 9.5 % lower, Welch p = 0.003) and 0.120 on the ordered side (3.5–4; 10.8 % lower, p = 0.001). Lowest single point at 2.25 (0.103 ± 0.004).
- **Escape ratio peaks at the transition** (0.34 ± 0.03 at 2.25), unlike 2D where it has no peak. The control school is caught more often when ordered (γc,NF 0.14 → 0.17).
- **Spacing no longer explains captures:** correlation between capture rate and nearest-neighbour distance R = −0.15 over the points (2D: the dip on the ordered side came from the looser school).

### Attack direction in 2D (#14)

`data/angle_2d.jsonl`: μ_alg 0.3, 0.9, 2 × attack angle 0 (front) to 180° (behind) by 45° (±10° noise), 20 runs each (`python3 -m scripts.sweep_angle OUT.jsonl 0.3,0.9,2 0:180:45 20 2`); figure `figures/angle_2d.png` (`python3 -m scripts.plot_angle data/angle_2d.jsonl figures/angle_2d.png`).

- **No effect of the attack angle** on the first attack: time to first capture 5–10 and captures in the first 20 time units 2.4–4.0 for all angles, differences within about 2 standard errors and without trend. Over the whole attack (120 time units) no effect either. One sentence in the report at most, unless 3D shows something.

### Attack direction in 3D (#14)

`data/angle_3d.jsonl`: same protocol in 3D, with the alignment strengths that match the 3D phases (polarization 0.05, 0.22 and 0.78 against 0.04, 0.50 and 0.87 in 2D): μ_alg 0.5, 1.75 (the transition), 3.5 × attack angle 0 to 180° by 45° (±10° noise), 20 runs each (`python3 -m scripts.sweep_angle OUT.jsonl 0.5,1.75,3.5 0:180:45 20 3`); figures `figures/angle_3d.png` and `.pdf`. Code 7a517bc.

Captures over the whole attack (120 time units), by angle:

| μ_alg | 0° (front) | 45° | 90° | 135° | 180° (behind) |
|---|---|---|---|---|---|
| 0.5 | 12.6 | 13.6 | 14.3 | 12.6 | 13.5 |
| 1.75 | 13.4 | 12.2 | 14.2 | 13.6 | 12.6 |
| 3.5 | 15.3 | 13.4 | 13.8 | 13.7 | 13.2 |

- **No effect of the attack angle in 3D either**, as in 2D: everything lies between 12.2 and 15.3 with no trend, at any alignment.
- **One isolated contrast on the start of the attack**, at μ_alg 0.5: the time to the first capture is 16.5 ± 2.3 for a frontal attack against 6.9 ± 0.8 from behind (Welch p = 0.0008, which passes a Bonferroni threshold of 0.05/15 = 0.0033 for the 15 comparisons made). It does not replicate: at μ_alg 1.75 the frontal attack is the *fastest* (6.2) and at 3.5 the five angles are flat. We do not read it as an effect.

**For the report.** The attack direction changes nothing, in 2D and in 3D, over the whole attack and on the first attack. One sentence, and a note that this does not reproduce the direction dependence reported for marlins on sardines (Bartashevich et al. 2024), most likely because our predator keeps hunting after the first pass instead of making discrete passes.

### Surface (#14)

3D, surface 2 units above the top of the school, μ_alg 0 to 4 by 0.5, 20 runs each, predator attacking horizontally (`data/surface_horiz.jsonl`, `surface=true`) or from below (`data/surface_below.jsonl`, `surface=true pred_below=true`), e.g. `python3 -m scripts.sweep_alignment OUT.jsonl 0:4:0.5 20 3 surface=true`. Figure `figures/surface.png` against the 3D sweep without surface (`python3 -m scripts.plot_sweeps OUT.png "no surface=data/sweep_3d.jsonl" "surface, horizontal=data/surface_horiz.jsonl" "surface, from below=data/surface_below.jsonl"`). Code 67c4da5, ae77905 and f366a61, same simulation code.

- **No clear effect of the surface**, for either attack direction: capture rate and escape ratio within error bars of the sweep without surface at almost every point; polarization unchanged.
- Lowest capture rate at 2.5 from below (0.104 ± 0.007), near the transition; with a horizontal attack the curve is flat between 0.5 and 3 (0.107–0.112) and higher at both ends (0.121 at 0, 0.126 at 4). With 20 runs neither dip is significant on its own.

### Confused predator in 2D (#11)

**Rule** (`confusion_range` in `Params`, after Eq 3 of Olson et al. 2013, P_capture = 1/A_NV). The catch probability of each prey in reach (unchanged otherwise) is divided by A, the number of prey in front of the predator within `confusion_range` of that prey, the prey itself included. A counts all the prey in front, not only the Voronoi neighbours, and ignores occlusion. Only the catch changes: the predator still heads for the prey weighted by their unconfused catch probability, so that one thing changes at a time. The control school is attacked by the same confused predator. `confusion_range = 0` (default) is the original predator. Demšar et al. (2015) could not be read (paywall), so the rule follows Olson et al. only.

**Sweeps.** Same protocol and seeds as the 2D sweep (Table S1, D = 0.5, μ_alg 0 to 1.6 by 0.1, 40 runs, control school):

- `data/confusion_r1.jsonl`: radius 1 (= preferred distance r_d), `confusion_range=1.0`. 10.6 captures per run (19.6 for the original predator).
- `data/confusion_r3.jsonl`: radius 3 (= catch radius), `confusion_range=3.0 kill_rate=1.0`. With the attack rate of Table S1 only 2–5 captures were left per run, too few to measure, so the attack rate γ_a is 3 times higher (1 instead of 1/3). It sets the level of captures; the comparison is made on the shape (capture rate divided by its mean) and on R_esc, a ratio. 6.6 captures per run, still noisier than the other sweeps.

Commands: `python3 -m scripts.sweep_alignment OUT.jsonl 0:1.6:0.1 40 2 confusion_range=1.0` (and `confusion_range=3.0 kill_rate=1.0`). Figure `figures/confusion.png`: `python3 -m scripts.plot_sweeps --relative --title=2D figures/confusion.png "original=data/sweep_control.jsonl" "radius 1=data/confusion_r1.jsonl" "radius 3, 3x attack=data/confusion_r3.jsonl"`. Code: the simulation code of 9241a40 for both (lines recorded as `281b158-dirty` for radius 1 and `9241a40-dirty` for radius 3: the sweeps were started before the commits, with the same simulation code). Polarization is identical to the original sweep at every point (same seeds, confusion only acts during the attack).

Pooled capture rates (Welch tests between groups of runs), disordered side μ_alg 0–0.5, transition 0.8–1.1, ordered side 1.3–1.6:

| Predator | disordered | transition | ordered | transition vs disordered | transition vs ordered | lowest point | R(γc, NND) over points |
|---|---|---|---|---|---|---|---|
| original | 0.170 ± 0.002 | 0.152 ± 0.003 | 0.171 ± 0.003 | 10.4 % lower, p < 10⁻⁵ | 11.1 % lower, p < 10⁻⁴ | 0.8 | −0.70 |
| confused, radius 1 | 0.091 ± 0.002 | 0.084 ± 0.002 | 0.087 ± 0.002 | 8.5 % lower, p = 0.006 | 4.2 % lower, p = 0.23 | 1.0 | −0.05 |
| confused, radius 3 (γ_a × 3) | 0.057 ± 0.001 | 0.057 ± 0.002 | 0.049 ± 0.002 | 1.0 % lower, p = 0.81 | 15.6 % **higher**, p = 0.003 | 1.6 | +0.77 |

(R with the inter-individual distance IID: −0.80, −0.19, +0.70.)

- **The larger the confusion radius, the more the protection moves from the transition to the ordered phase**, as expected in report 1 (ordered schools are the densest: nearest-neighbour distance 0.66 at μ_alg 1.5 against 0.73–0.76 below the transition).
- **Radius 1:** the group optimum is still there, shifted from 0.8 to 1.0 and shallower; the ordered side catches up with the transition (difference no longer significant).
- **Radius 3:** no optimum at the transition any more; the fewest captures are in the ordered phase (1.2–1.6), 15.6 % below the transition.
- **The link between spacing and captures reverses:** looser schools were caught less by the original predator (R = −0.70 with NND); against the confused predator with radius 3 they are caught more (R = +0.77). This supports the reading of report 1: on the ordered side the dip came from the school structure, and its sign depends on the predator.
- **Escape ratio:** radius 1, higher than the original on the disordered side (0.14–0.21 against 0.00–0.11) and highest at the transition (0.32 ± 0.05 at 1.0); radius 3, 0.05–0.22 up to 0.9 and −0.09 to 0.11 from 1.1, so close to 0 in the ordered phase, but with errors of ± 0.06–0.09.

**For the report.** The benefit of the transition depends on the predator: it holds against a weakly confused predator and disappears when confusion counts all the prey within the catch radius, where tight ordered schools are best. To quote with the caveats: one noise level (D = 0.5), confusion rule of Olson et al. adapted to a continuous catch probability, attack rate tripled for radius 3.

### Confused predator in 3D (#10, #11)

Same rule and same protocol as in 2D, in 3D, μ_alg 0 to 4 by 0.25, 40 runs per point (80 at the nine pooled points for radius 1, see below), control school. Reference: the 3D sweep without confusion, `data/sweep_3d.jsonl`, same seeds, so polarization is identical at every point. Figure `figures/confusion_3d.png` and `.pdf` (`python3 -m scripts.plot_sweeps --relative --title=3D OUT "original=data/sweep_3d.jsonl" "radius 1=data/confusion_3d_r1.jsonl" "radius 3, 3x attack=data/confusion_3d_r3.jsonl"`).

- `data/confusion_3d_r1.jsonl`: radius 1 (= r_d), `confusion_range=1.0`. 7.7 captures per run (13.7 without confusion). 1040 runs: 40 seeds at all 17 alignment strengths, plus **40 more seeds (40–79) at the nine points of the three pooled groups** (0, 0.25, 0.5, 1.75, 2, 2.25, 3.5, 3.75, 4), run on 2026-12-09 to turn the p = 0.086 trend of the first 680 runs into a test (`python3 -m scripts.sweep_alignment OUT.jsonl 0,0.25,0.5,1.75,2,2.25,3.5,3.75,4 80 3 confusion_range=1.0`). The pooled groups below therefore rest on 240 runs each, the other eight points still on 40, so error bars are uneven across the figure. Codes 8cbdc4d (540 runs), 2bc4723 (140) and 315bce2 (360); the simulation code is identical between all three.
- `data/confusion_3d_r3.jsonl`: radius 3 (= catch radius), `confusion_range=3.0 kill_rate=1.0`, attack rate tripled as in 2D. 3.36 captures per run and 38 runs out of 680 with no capture at all, so it is the noisiest sweep of the project; read it with that in mind.

Pooled capture rates (Welch tests), same groups as in 3D without confusion: disordered μ_alg 0–0.5, transition 1.75–2.25, ordered 3.5–4.

| Predator (3D) | disordered | transition | ordered | transition vs disordered | transition vs ordered | lowest point | R(γc, NND) |
|---|---|---|---|---|---|---|---|
| original | 0.1178 ± 0.0027 | 0.1066 ± 0.0025 | 0.1195 ± 0.0029 | 9.5 % lower, p = 0.003 | 10.8 % lower, p = 0.0009 | 2.25 | −0.15 |
| confused, radius 1 (240 runs/group) | 0.0683 ± 0.0015 | 0.0642 ± 0.0015 | 0.0610 ± 0.0015 | 6.0 % lower, p = 0.052 | 5.1 % **higher**, p = 0.13 | 3.0 | +0.71 |
| confused, radius 3 (γ_a × 3) | 0.0219 ± 0.0012 | 0.0283 ± 0.0014 | 0.0313 ± 0.0016 | 28.8 % **higher**, p = 0.002 | 9.8 % lower, p = 0.22 | 1.0 | −0.81 |

(R with the inter-individual distance IID: −0.32, +0.66 and −0.71.)

- **Radius 1: the group optimum is weakened, not removed, and the ordered side catches up.** The transition stays 6.0 % below the disordered phase (p = 0.052, against 9.5 % and p = 0.003 without confusion) but is no longer distinguishable from the ordered phase (5.1 % above it, p = 0.13, against 10.8 % below and p = 0.0009 without confusion). The lowest point is at μ_alg 3.0. This matches 2D at the same radius, where the optimum also survived, shifted (0.8 → 1.0) and shallower, with the ordered side catching up; only radius 3 reversed it in 2D, there with p = 0.003. This comparison depends on the chosen group boundaries (transition vs disordered: p from 0.025 to 0.10 when the bounds are moved), and a bootstrap over the whole curve cannot locate the minimum (95 % interval 0.75–4.0); the only robust statement is that the lowest point never falls in the disordered phase (0 of 5000 resamples).
  **The first 680 runs said otherwise and were wrong.** With 40 seeds per point the transition was 8.5 % *below* the ordered phase at p = 0.086, which read as a reversal in the making. Doubling the three groups to 240 runs each moved that comparison the wrong way, p from 0.086 to 0.13 and the gap from 8.5 % to 5.1 %, while the comparison with the disordered side strengthened (p from 0.37 to 0.052). A real effect shrinks its p-value and keeps its size when the sample doubles; this one did the opposite, so the apparent reversal was noise. **Do not write that the optimum disappears or moves to the ordered phase.**
- **Why 3D amplifies confusion: the ordered phase is much denser than the transition in 3D, not because a prey has more neighbours.** Measured on equilibrated schools (`python3 -m scripts.neighbour_counts`, code 7a517bc; Table S1, D = 0.5, end of equilibration, seeds 0–2, the same schools as runs 0–2 of the sweeps, largest cluster, all 400 prey): mean number of prey within radius r of a prey, itself included (confusion counts only the prey in front of the predator, so these are upper bounds).

  | | disordered | transition | ordered | ordered / transition |
  |---|---|---|---|---|
  | 2D (μ_alg 0.3 / 0.9 / 1.5), r = 1 | 2.65 | 2.51 | 3.74 | 1.5 × |
  | 3D (μ_alg 0.5 / 1.75 / 3.5), r = 1 | 2.44 | 2.56 | 5.85 | 2.3 × |
  | 2D, r = 3 | 17.6 | 17.2 | 28.0 | 1.6 × |
  | 3D, r = 3 | 37.3 | 37.3 | 95.9 | 2.6 × |

  At radius 1 the disordered and transition schools have the same count in 2D and 3D (about 2.5): the 14 against 6 Voronoi neighbours do not fall within radius 1. What differs is the contrast: when the school orders, its nearest-neighbour distance drops by about 30 % in 3D (0.85 → 0.61, transition → ordered) against about 13 % in 2D (0.78 → 0.68, without the loose seed below), and a shorter spacing packs more prey into a ball than into a disc. So the confused predator is hindered far more by ordered schools in 3D, which removes the advantage of the transition at radius 1 already. One 2D seed at the transition (seed 2, NND 0.99) is looser than the others; the 2D transition values are noisy.
  Inside the attack, the confusion count A_NV at radius 1 goes from 1.2 (disordered) to 2.5 (ordered) in 3D, a factor 2.1, against 1.4 to 1.8 in 2D, a factor 1.3: the same radius separates the phases about twice as strongly in 3D.
- **Radius 3 does not continue the trend, it goes the other way:** the fewest captures are now in the *disordered* phase, the lowest point is at μ_alg 1.0, and R(γc, NND) returns to −0.81, the sign of the original predator. In 2D radius 3 gave the opposite, the ordered phase best and R = +0.77. The explanation is in the rule itself, below.
- **Escape ratio:** at radius 1, peak 0.22 at the transition (1.75) against 0.30 at 2.25 without confusion, falling to −0.06 at 3.5. At radius 3 it is **negative everywhere**, −0.05 (disordered), −0.36 (transition), −0.83 (ordered), with a spread of about ± 0.09 between points: against a strongly confused predator the fleeing school is caught *more* than the control school that ignores the predator, and the penalty grows with order.

**Why the confusion rule stops protecting at radius 3 in 3D.** Measured inside the attack, by recording every call to `confusion_count` (fleeing school only, `control=False`, 6 seeds per point). The catch rate per step is `mean_i[(R − d_i)/R / A_i] · γ_a · dt`, so the quantity that matters is the mean of 1/A over the targets, not the inverse of the mean of A. The decomposition reproduces the observed captures to within 10 %, which validates it:

| μ_alg | A_NV | mean(1/A) | proximity (R − d)/R | rate per step | predicted captures | actual |
|---|---|---|---|---|---|---|
| 0.5 | 25.3 | 0.0617 | 0.356 | 0.02225 | 2.61 | 2.83 |
| 1.75 | 23.1 | 0.0740 | 0.341 | 0.02522 | 2.92 | 2.67 |
| 3.5 | 35.4 | 0.0650 | 0.385 | 0.02599 | 2.89 | 2.67 |

A_NV rises by 40 % from the disordered to the ordered phase, but mean(1/A) stays flat (0.062, 0.074, 0.065): in the ordered phase the inverse of the mean would be 0.028, while the real quantity is 0.065, more than twice as large. The distribution of A is wide enough that the predator always finds poorly surrounded targets, and those make all the captures. The confusion penalty is then effectively the same in all phases, and what is left is proximity, which favours the tight ordered school (nearest-neighbour distance 0.63 against 0.87). This does not happen in 2D, where A_NV only reaches 10–14 at radius 3 and its mean is still representative. Contact time is not involved: the predator has prey within the catch radius in 93–98 % of steps in every phase, with about 7 prey in reach.

**For the report.** The 2D conclusion holds in 3D and is reached with a smaller confusion radius: at radius 1 the ordered side has already caught up with the transition, which 2D only reached at radius 3, because ordered schools are much denser than the transition in 3D (about 2.3 times more prey within radius 1, against 1.5 times in 2D; the count at the transition is the same in 2D and 3D). The optimum itself is weakened, not removed: it still holds against the disordered side at p = 0.052 over 240 runs per group. Do not write that it disappears or moves to the ordered phase, the 680-run version of this sweep suggested that and the extra 360 runs refuted it. Radius 3 in 3D should not be read as a biological result: it shows that the rule of Olson et al. stops separating the phases once A_NV is large and widely spread, and we recommend quoting it only as a limit of the rule. Same caveats as in 2D.

## Points for the Discussion (report 2)

- **Hypothesis of report 1 confirmed.** Report 1 expected that a confused predator would move the minimum towards the dense ordered phase, because on the ordered side the protection at the transition comes from the looser structure. It does at moderate confusion: in 2D the minimum moves further towards the ordered phase with a larger radius, in 3D the ordered side has already caught up with the transition at radius 1 (the optimum is weakened, not removed), and the link between spacing and captures reverses in both (see the confusion entries above). Radius 3 in 3D does not continue the trend (the disordered phase is then caught least): with about 23–35 prey around each target, the predator always finds poorly surrounded ones, so the penalty becomes the same in all phases (see « Why the confusion rule stops protecting at radius 3 in 3D »). Quote it as a limit of the rule, not as a biological result. The benefit of the transition depends on the predator.
- **Attack direction: why no effect, unlike Bartashevich et al. (2024).** In their drone data (striped marlin against sardines, 104 attacks with a measured angle), attacks from the side were the most common, then from behind, then from the front; side attacks most often led to a fountain, and non-fountain escapes mostly followed attacks from behind. Their model, adapted from Klamser & Romanczuk and also in 2D, has prey that flee at an angle Δα to the predator's path; at the optimal Δα ≈ 30° predators get closest to prey when attacking from the side, and least close from behind. Two differences in our model probably explain why the direction does not matter: our prey flee straight away from the predator (no flee angle), and our predator keeps hunting inside the school for the whole attack instead of making discrete passes, so the direction it came from is soon lost. Testing their result would need a flee angle and a predator that attacks in passes. Note also that they measure the distance between predator and prey, not captures. Source: Commun. Biol. 7:1586, open access (PMC11603345).
- **Surface: no explanation tested.** Their model is 2D because fountains happen mostly in a horizontal plane just below the surface; they do not model vertical attacks. Our surface and attack from below change nothing within error bars. One possibility, not checked: the prey flee sideways along the surface, which then does not trap them. Write it as a null result, not as an explanation.
- **Interception set aside (#12, #13).** Announced in report 1, so the report must say why: pursuit predators among fish do not seem to intercept. Bluefish use deviated pursuit rather than parallel navigation (McHenry, Johansen, Soto, Free, Paley & Liao 2019, The pursuit strategy of predatory bluefish (*Pomatomus saltatrix*), Proc. R. Soc. B 286(1897):20182934, doi 10.1098/rspb.2018.2934; not yet in `references.bib`). The combination of both changes planned in report 1 falls with it.
- **Limits.** One noise level (D = 0.5). Escape ratio still noisy with 40 runs per point (report 1 asked for more), and only 20 runs per point for attack direction and surface. Confusion rule of Olson et al. adapted to a continuous catch probability; attack rate tripled for radius 3 (comparison on shapes only). In 3D at radius 1 the optimum is weakened rather than removed (6.0 % below the disordered side, p = 0.052 over 240 runs per group; no longer separable from the ordered side, p = 0.13); the apparent move to the ordered phase seen with 40 runs per point did not survive 80. Radius 3 in 3D is a limit of the confusion rule, not a result on the school (see the 3D confusion entry). The 3D transition is not comparable at equal μ_alg with 2D (neighbour counter, see the 3D entry). Attacks from above, announced in report 1, were not run.

## Report 3: shepherd

### Control school without shepherd (#18)

200 prey, 40 runs per alignment strength, same seeds with and without the shepherd (`shepherd=false`: the prey do not see it). 2D: μ_alg 0 to 2 by 0.2 (`data/shepherd_2d_200_speed.jsonl`, `data/shepherd_2d_200_control.jsonl`, code cfe8dd7). 3D: μ_alg 0 to 4 by 0.5 (`data/shepherd_3d_200_speed.jsonl`, `data/shepherd_3d_200_control.jsonl`, code 94aa125). Speed: length of the path of the school center / time (1 = speed of one prey). Figures `figures/shepherd_control_2d.png` and `figures/shepherd_control_3d.png` (`python3 -m scripts.plot_shepherd --speed OUT.png "with shepherd=SWEEP.jsonl" "without shepherd=CONTROL.jsonl"`).

| | μ_alg | speed with | speed without | in lane with | in lane without |
|---|---|---|---|---|---|
| 2D | 0.4 | 0.278 | 0.101 | 0.91 | 0.96 |
| 2D | 0.8 | 0.616 | 0.346 | 0.91 | 0.42 |
| 2D | 1.4 | 0.819 | 0.815 | 0.86 | 0.18 |
| 2D | 2.0 | 0.871 | 0.875 | 0.71 | 0.15 |
| 3D | 1.0 | 0.538 | 0.097 | 0.98 | 1.00 |
| 3D | 2.0 | 0.730 | 0.460 | 0.99 | 0.15 |
| 3D | 4.0 | 0.850 | 0.818 | 0.92 | 0.11 |

- **Below the transition, the shepherd makes the school faster**: 2.8 times in 2D (μ_alg 0.4) and 5.5 times in 3D (μ_alg 1.0). The prey flee in the same direction, so the school becomes more ordered.
- **Above the transition, it mostly guides the school.** The speed is almost the same with and without it (0.871 and 0.875 in 2D at μ_alg 2, 0.850 and 0.818 in 3D at μ_alg 4), but the school stays in the lane: 71 % of the prey against 15 % in 2D, 92 % against 11 % in 3D.
- **Limit: the shepherd can split an ordered school.** In 3D at μ_alg 4, the school splits in 5 runs out of 40 with the shepherd and in none without it, so the splits come from the shepherd and not from the school itself.
- The disordered school stays in the lane without a shepherd (0.96 in 2D at μ_alg 0.4) only because it almost does not move.

### Size of the school in 2D (#18)

Same sweep with 400 prey, the school size of reports 1 and 2, with and without the shepherd (`data/shepherd_2d_400_speed.jsonl`, `data/shepherd_2d_400_control.jsonl`, 40 runs per alignment strength, code 1c48986), compared with 100 prey (`data/shepherd_2d_100.jsonl`) and 200 prey (`data/shepherd_2d_200_speed.jsonl`). Figures `figures/shepherd_2d_size.png` and `figures/shepherd_control_2d_400.png`. Groups of report 2: transition = μ_alg 0.8 and 1.0, ordered = 1.4 and 1.6 (80 runs each, Welch t-test, p not corrected).

| prey | laps, transition | laps, ordered | p | in lane, transition | in lane, ordered | p |
|---|---|---|---|---|---|---|
| 100 | 1.044 | 1.147 | < 0.001 | 0.93 | 0.93 | 0.23 |
| 200 | 0.917 | 1.029 | < 0.001 | 0.89 | 0.83 | < 0.001 |
| 400 | 0.776 | 0.702 | 0.049 | 0.74 | 0.54 | < 0.001 |

- **The larger the school, the better the transition compared with the ordered school.** The ordered school does more laps with 100 and 200 prey, but fewer with 400. This last difference is weak (p = 0.049).
- **The clear effect is on the lane**: no difference with 100 prey, 0.89 against 0.83 with 200, 0.74 against 0.54 with 400.
- **The control gives the same result as with 200 prey**: with 400 prey the shepherd makes the school 2.6 times faster at μ_alg 0.4, and does not make it faster from 1.2.
- **Limit:** the settings of the shepherd and the width of the lane are the same for the three sizes, so a large school is also harder to guide for this reason.

### Comparison with earlier work (#18)

The numbers of the papers have to be checked in the papers before quoting them (Hoshi et al. is in Japanese).

| | School | Guide | What it knows | Task |
|---|---|---|---|---|
| Hoshi et al. (2019) | 10 to 50 fish, 3D | 1 | center of the school, farthest fish | bring the school to a point |
| Paranjape et al. (2018) | 5 and 16 birds in simulation, 3D | 1 drone | center and speed of the flock, birds near the drone | push the flock out of a zone |
| Van Havermaet et al. (2024) | 30 and 60 fish, 2D | 20 and 40 robots | fish, robots and path near each robot | keep the group between two lines |
| Ours | 100 to 400 fish, 2D and 3D | 1 | the fish it sees (Voronoi neighbours), the track | follow a track |

- **Hoshi et al.: same trend.** Their disordered schools are always guided, and the 4 failures are all with aligned schools of more than 41 fish. In our 2D sweeps the ordered schools also leave the lane more with 200 and 400 prey, and in 3D only ordered schools split (5 runs out of 40 at μ_alg 4). But they measure if all the fish arrive at the point, and we measure the time in the lane, so we only compare the trend.
- **Van Havermaet et al.: same problems, but we only use one shepherd.** Their group leaves the path in sharp turns and when it swims faster. We have the same: with turns two times tighter, the fraction of prey in the lane goes from 0.87 to 0.59 (200 prey, μ_alg 1.2, `data/shepherd_2d_200.jsonl` and `data/shepherd_2d_tight.jsonl`), and our ordered schools are the fastest ones and the hardest to keep in the lane in 2D. Their robots do better on a wide path, where all the fish stay inside after some time. With one shepherd and 400 prey, we only keep 0.74 of the prey in the lane at the transition.
- **Paranjape et al.: only the idea.** Our 3D shepherd uses their 5 points around the flock, one after the other. Their flocks are too small to compare the numbers.

### Limits of the shepherd (#18)

- **One flee rule.** The prey always flee straight away from the shepherd, with the same strength.
- **No maximum distance.** The Voronoi neighbours of the shepherd flee even if it is far away. A real fish would not see it.
- **Same settings for all the sizes.** The distance and the angle of the shepherd were chosen on a few alignment strengths. With other settings, the ordered or the large schools could be easier to guide.
- **The shepherd has an advantage:** it knows the track and it is two times faster than the prey.
- **One noise level** (D = 0.5), and no obstacle on the track.
- **Only simulations.** We do not compare with real fish.

**For the report.** We did not find a study with one shepherd that only sees a part of a large school and where the alignment strength changes across the transition, so this is our contribution. Earlier work goes in the same direction: aligned and fast groups are harder to guide. To quote with the limits above, mainly the same settings for all the sizes.

## To do

- **Optional:** information transfer of Fig 2B.
- The PDF and LaTeX source of each report go in `report/` too (Moodle instructions).
