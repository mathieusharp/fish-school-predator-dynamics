# Fish school predator dynamics

Group project for the Collective Behaviour course at the Faculty of Computer and Information Science, University of Ljubljana (2026/27).

**Report 1:** [`report/report_1.pdf`](report/report_1.pdf) (literature review, reimplementation, reproduction, plan).
**Report 2:** [`report/report_2.pdf`](report/report_2.pdf) (3D model, confused predator, attack direction and surface).

## Starting point

Klamser & Romanczuk (2021). Collective predator evasion: Putting the criticality hypothesis to the test. PLoS Computational Biology. [doi:10.1371/journal.pcbi.1008832](https://doi.org/10.1371/journal.pcbi.1008832), [original code](https://github.com/PaPeK/PredatorPrey) (C++).

The paper simulates a 2D school of 400 fish attacked by one predator.

- **Prey.** Each fish swims at constant speed. It keeps a preferred distance to its neighbors, aligns with them, and flees when the predator is close. The alignment strength sets the state of the school: low alignment gives a disordered swarm, high alignment a polarized school, and between the two there is an order–disorder transition.
- **Predator.** It is twice as fast as the prey. It appears from an almost random direction, heads for the school, then for the prey in front of it, and catches prey with a probability that grows when it gets closer.
- **Main results.** The predator catches the fewest fish when the school is at the transition between disorder and order. This is not because the school escapes better there, but because it is more spread out. When the alignment strength of each fish is left to evolve, the fish end up far in the ordered phase: the transition is best for the group, but evolution does not keep it there.

<p align="center"><img src="docs/run.gif" width="49%" alt="A predator (red) attacking a school of 400 prey in 2D"> <img src="docs/run_3d.gif" width="49%" alt="The same attack in 3D"></p>

*One run of our Python model with the default parameters of the C++ code (alignment strength 2, seed 1), in 2D (left, ordered school) and 3D (right), made with `python3 -m scripts.animate` and `python3 -m scripts.animate 3` (see [Animation](#animation)).*

## Research question

Is the order–disorder transition still special when the agent that perturbs the school changes? The paper shows that a school at the transition is caught least by one simple predator. We ask two questions:

1. Does this optimum hold for a more realistic predator, one that is confused by many prey, in 2D and in 3D? (Interception was set aside, see below.)
2. Does the transition also make it easiest for a single shepherd to move the school without breaking it?

We only change the agent and keep the prey rules of the paper.

## Approach

Each step changes only the agent that perturbs the school. This agent only uses local information (what it can see around it). Every step uses the same sweep over the alignment strength (0 to 1.6 in 2D, 0 to 4 in 3D, at least 40 runs per value), so the results can be compared directly. The predators are also tested on the control school of the paper, which does not flee.

**1. Reproduction (report 1, done).** We rewrote the model in Python ([`predprey/`](predprey/)), checked it against the original C++ code, and reproduced the group optimum of the paper (Fig 2 at noise D = 0.5). See [Results so far](#results-so-far).

**2. Improved predator: confusion, attack direction and surface (report 2, done).** See [Results so far](#results-so-far).

Our reproduction shows two effects. On the ordered side of the transition, the low capture rate comes from the structure of the school (it is more spread out). On the disordered side, it comes from fleeing. Each change of the predator targets one of them. Both predators only use the prey they can see. Interception is set aside for now: fish pursuit predators do not seem to intercept (bluefish use deviated pure pursuit, [McHenry et al., 2019](https://doi.org/10.1098/rspb.2018.2934)).

| Change | What the predator does | Effect targeted | Expected |
|---|---|---|---|
| **Confusion** ([Olson et al., 2013](https://doi.org/10.1098/rsif.2013.0305); [Demšar et al., 2015](https://doi.org/10.1016/j.ecolmodel.2015.02.018)) | Its chance of making a catch decreases when many prey are within a confusion radius, counted among all the prey it sees (not only its Voronoi neighbors). In the original model this chance does not depend on their number. | Structure | Confusion protects dense schools, and ordered schools are the densest, so the minimum should move toward the ordered phase. |
| **Interception** (set aside, [#12](https://github.com/mathieusharp/fish-school-predator-dynamics/issues/12)) | It heads for the predicted position of the prey it hunts (from their velocity) instead of their current position. | Fleeing | Not run: fish pursuit predators do not seem to intercept (see above). |

- *Measure.* Capture rate and escape ratio against alignment strength, with the original predator as reference.
- *3D.* The comparison is then made in three dimensions: headings become 3D unit vectors (the code already stores directions as vectors, not angles) and neighbors are computed with a 3D Voronoi diagram. We check whether the capture-rate minimum is still at the transition in 3D. We also vary the attack direction relative to the school heading (front, side, rear), in 2D and 3D: drone videos of marlins attacking sardines show that the escape of the school ("fountain effect") depends on it ([Bartashevich et al., 2024](https://doi.org/10.1038/s42003-024-07267-2)).
- *Surface.* In 3D, the sea surface is added as a wall the prey cannot cross, and the predator can attack from below. Schools do not usually swim just below the surface, but many predators (dolphins, tuna, marlin) drive them up against it into bait balls.

**3. Shepherd (report 3, the most original part).**
- *What changes.* The predator no longer tries to catch fish. It tries to move the whole school to a target region without breaking it apart.
- *Why it is new.* [Strömbom et al. (2014)](https://doi.org/10.1098/rsif.2014.0719) solved this with a single sheepdog, but their sheep do not align with each other and stop when the dog is far. Fish never stop and align strongly, so the shepherd has to deflect a moving school without making it flee and split. [Van Havermaet et al. (2024)](https://doi.org/10.1038/s41598-024-65894-5) guide simulated fish, but with a ring of many robots. [Shibayama & Kawashima (2026)](https://arxiv.org/abs/2603.28200) guide small groups of 5 to 8 real fish with one virtual agent shown on a screen and trained by reinforcement learning; the guidance gets worse as the group grows, and more agents do not help. Whether one agent can steer a large aligned school, and which alignment strength makes it easiest, has not been tested.
- *How.* We adapt the two rules of Strömbom (collect the school when it is spread out, drive it when it is grouped) to the fish model. Their dog knows the positions of the whole flock; our shepherd only uses the fish it can see.
- *Measure.* Fraction of the school that reaches the target, time needed, number of groups the school splits into, all against alignment strength. Comparison with the robot groups of Van Havermaet et al.
- *Expected.* Near the transition the school responds strongly to a perturbation but stays in one group, so it may be the easiest to steer. A strongly ordered school may resist turning, and a disordered one may split.

| Report | Date | Content | Status | [Milestone](https://github.com/mathieusharp/fish-school-predator-dynamics/milestones) |
|---|---|---|---|---|
| 1 | 13 Nov 2026 | Literature review, Python reimplementation, validation against C++, reproduction of the group optimum | Done | Report 1 |
| 2 | 11 Dec 2026 | Confused predator, in 2D then 3D, attack direction and surface | Done (interception set aside) | Report 2 |
| 3 | 8 Jan 2027 | Shepherd, final report, video | Next | Report 3 (final) |

## Background

| Paper | What we use from it |
|---|---|
| Vicsek et al. (1995), Couzin et al. (2002) | Self-propelled particles with alignment: the order–disorder transition |
| Mora & Bialek (2011), Muñoz (2018) | Criticality hypothesis: living groups would sit near a transition |
| Klamser & Romanczuk (2021) | Starting model and results |
| Bartashevich et al. (2024) | Real attack directions of marlins on sardines: attack direction of our 3D predator |
| Demšar et al. (2015), Olson et al. (2013) | Predator confusion and composite hunting tactics: basis of our confused predator |
| McHenry et al. (2019) | Bluefish use deviated pursuit, not interception: why the intercepting predator was set aside |
| Strömbom et al. (2014) | Single shepherd for sheep: basis of our shepherd |
| Van Havermaet et al. (2023, 2024) | Many robots that guide a herd or a fish school: comparison for our shepherd |
| Shibayama & Kawashima (2026) | One virtual agent that guides a few real fish: the closest single-agent work |

Full references are in the reports ([1](report/report_1.pdf), [2](report/report_2.pdf)).

## Results so far

All numbers, tests and the command of each sweep are in [`report/RESULTS.md`](report/RESULTS.md).

**Report 1: reproduction in 2D.** Alignment sweep, 17 alignment strengths × 40 runs, parameters of Table S1 of the paper ([`report/RESULTS.md`](report/RESULTS.md) has all numbers).

![Order transition and predation against alignment strength](report/figures/sweep.png)

- The order–disorder transition (peak of the susceptibility) is at alignment strength 0.8; the paper gives about 0.9.
- The capture rate is lowest at the transition: for alignment strengths 0.8–1.0 it is about 13 % lower than in the disordered (0–0.2) and in the ordered (1.4–1.6) phase (Welch t-tests, p < 1e-4).
- Fleeing helps on average (escape ratio about 0.1), but the escape ratio has no peak at the transition, as in the paper. With the control school we see that on the ordered side the dip comes mostly from the structure of the school, and on the disordered side mostly from fleeing.
- The original C++ code gives the same mean capture rate (0.161 against 0.163 for Python). Both are about 1.8 × the level of the paper's Fig 2C, with the same shape. Unlike the paper's, our escape ratio stops increasing in the ordered phase (noisy with 40 runs).

**Report 2: 3D, confused predator, attack direction and surface.**

<p align="center"><img src="report/figures/confusion.png" width="49%" alt="Confused predator in 2D"> <img src="report/figures/confusion_3d.png" width="49%" alt="Confused predator in 3D"></p>

- **3D.** The capture rate is still lowest at the transition, about 10 % lower than in the disordered and the ordered phase (p ≤ 0.003). The transition is at alignment strength 1.75 instead of 0.8–0.9. This is not an effect of the third dimension: the 2D code, like the C++ code, counts only one end of each Voronoi edge and so doubles the social forces ([#2](https://github.com/mathieusharp/fish-school-predator-dynamics/issues/2)), so 2D and 3D must be compared at twice the 2D value.
- **Confused predator.** Its catch probability is divided by the number of prey near its target (Olson et al., 2013). As expected, the protection moves from the transition toward the dense ordered phase. In 2D this needs a large confusion radius (radius 3: ordered phase 15.6 % below the transition, p = 0.003). In 3D a radius of 1 is already enough, because ordered schools are much denser in 3D: the ordered side catches up with the transition (p = 0.13), and the optimum is weakened but not removed (transition 6 % below the disordered phase, p = 0.052, 240 runs per group).
- **Limit of the rule.** At radius 3 in 3D the disordered phase is caught least. With 25 to 35 prey around each target, the predator always finds poorly surrounded ones, so the rule no longer separates the phases. We report it as a limit of the confusion rule, not as a result on fish.
- **Attack direction and surface.** No effect, in 2D and in 3D.

## Repository

| Path | Content |
|---|---|
| `predprey/` | Python model: `simulate(params, seed=...)` runs one attack; every run can be replayed from its seed |
| `scripts/` | Sweeps, comparison with the C++ code, figures, animation |
| `tests/` | Unit tests (`pytest`) |
| `docs/` | GIFs of the README (2D and 3D) |
| `report/` | Report source and PDF (reports 1 and 2 frozen in `report_1.pdf` and `report_2.pdf`), sweep data (`data/`), figures, numbers ([`RESULTS.md`](report/RESULTS.md)) |

## Quick start

Python ≥ 3.10. From the repository root:

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"   # numpy, scipy, matplotlib; pytest and ruff for development
pytest                    # optional: run the tests (about 1 min)
```

One attack in 2D with the default parameters of the C++ code (about 30 s):

```python
from predprey.params import Params
from predprey.simulation import simulate

r = simulate(Params(alg_strength=1.0), seed=0)  # Params(..., dim=3) for 3D
print(len(r["kills"]), "captures")  # 22 captures
```

All scripts are run from the repository root with `python3 -m scripts.NAME` and create their output folders. The tests run in the CI on Python 3.10 and 3.14. The exact package versions used for the report figures are in [`report/data/versions.txt`](report/data/versions.txt). Every result line records its seed and the commit of the code, so any run can be replayed.

## Animation

One attack, prey as black arrows and the predator in red, caught prey disappear. Each command writes a GIF and an mp4 (1280x720, 30 fps) and takes a few minutes. The mp4 needs [ffmpeg](https://ffmpeg.org) (`brew install ffmpeg` or `sudo apt install ffmpeg`).

```bash
python3 -m scripts.animate     # 2D, writes results/run.gif and results/run.mp4
python3 -m scripts.animate 3   # 3D, writes results/run_3d.gif and results/run_3d.mp4
```

The dimension is the only argument and defaults to 2. In 3D the three axes keep the same scale, so a distance is the same length whichever way it points, and the camera turns slowly around the school to show the depth.

## Reproducing the group optimum

Capture rate and polarization against alignment strength, with the parameters of Table S1 of the paper (Fig 2 at D = 0.5). Each run also attacks a copy of the school that does not flee (the control school of the paper), which gives the escape ratio R_esc = 1 − γc/γc,NF of Fig 2D, and records the structure of the school when the predator appears: inter-individual distance (mean over all pairs, inset of Fig 2C) and nearest-neighbor distance. Runs are spread over all cores (about 3 h for the command below on 8 cores) and an interrupted sweep restarts where it stopped.

```bash
python3 -m scripts.sweep_alignment results/sweep_control.jsonl 0:1.6:0.1 40   # alignment strengths 0 to 1.6, 40 runs each
python3 -m scripts.plot_sweep results/sweep_control.jsonl results/sweep_control.png    # prints a table and saves the figure
```

The sweep used in the reports, its figures and the numbers to quote are in [`report/RESULTS.md`](report/RESULTS.md) (`python3 -m scripts.report_figures --snapshots` redraws them, about 1 min).

## Reproducing report 2

The sweeps of report 2 use the same script, with the dimension as fourth argument and other parameters as `NAME=VALUE` (saved in each result line). They use the same seeds as above, so the schools are the same with and without confusion. Each command writes to `results/`; the files used in the report are in `report/data/` under the same names.

```bash
python3 -m scripts.sweep_alignment results/sweep_3d.jsonl 0:4:0.25 40 3                                       # 3D, original predator
python3 -m scripts.sweep_alignment results/confusion_r1.jsonl 0:1.6:0.1 40 2 confusion_range=1.0              # confused predator, 2D, radius 1
python3 -m scripts.sweep_alignment results/confusion_r3.jsonl 0:1.6:0.1 40 2 confusion_range=3.0 kill_rate=1.0  # 2D, radius 3, attack rate x3
python3 -m scripts.sweep_alignment results/confusion_3d_r1.jsonl 0:4:0.25 40 3 confusion_range=1.0            # 3D, radius 1
python3 -m scripts.sweep_alignment results/confusion_3d_r3.jsonl 0:4:0.25 40 3 confusion_range=3.0 kill_rate=1.0  # 3D, radius 3
python3 -m scripts.sweep_angle results/angle_2d.jsonl 0.3,0.9,2 0:180:45 20 2                                 # attack direction, 2D
python3 -m scripts.sweep_angle results/angle_3d.jsonl 0.5,1.75,3.5 0:180:45 20 3                              # attack direction, 3D
python3 -m scripts.sweep_alignment results/surface_horiz.jsonl 0:4:0.5 20 3 surface=true                      # surface, horizontal attack
python3 -m scripts.sweep_alignment results/surface_below.jsonl 0:4:0.5 20 3 surface=true pred_below=true      # surface, attack from below
python3 -m scripts.neighbour_counts                                                                            # neighbors within the confusion radius (prints a table)
```

In 3D at radius 1, the nine points of the three phase groups have 80 runs instead of 40. The sweep restarts where it stopped, so this command, run on the same file, adds seeds 40 to 79:

```bash
python3 -m scripts.sweep_alignment results/confusion_3d_r1.jsonl 0,0.25,0.5,1.75,2,2.25,3.5,3.75,4 80 3 confusion_range=1.0
```

Figure 1 of report 2, from the data of the report:

```bash
python3 -m scripts.plot_sweeps --relative --title=2D report/figures/confusion.pdf "original=report/data/sweep_control.jsonl" "radius 1=report/data/confusion_r1.jsonl" "radius 3, 3x attack=report/data/confusion_r3.jsonl"
python3 -m scripts.plot_sweeps --relative --title=3D report/figures/confusion_3d.pdf "original=report/data/sweep_3d.jsonl" "radius 1=report/data/confusion_3d_r1.jsonl" "radius 3, 3x attack=report/data/confusion_3d_r3.jsonl"
```

`plot_sweeps` also prints the table of each sweep; `python3 -m scripts.plot_angle report/data/angle_3d.jsonl OUT.png` draws the attack direction results.

## Running the original C++ code

Optional: only needed to check our Python model against the original code. All results can be reproduced without it.

```bash
sudo apt install libhdf5-dev libgsl-dev libcgal-dev libgmp-dev libboost-system-dev libboost-thread-dev
pip install -e ".[cpp]"   # adds h5py
git clone https://github.com/PaPeK/PredatorPrey.git local/PredatorPrey
make -C local/PredatorPrey LFLAGS="-lgsl -lgslcblas -lm -lgmp -lboost_system -lboost_thread"
```

Quick comparison with the Python model, default parameters of the C++ code (runs are spread over all cores; one C++ run takes about 15 s):

```bash
python3 -m scripts.run_cpp local/PredatorPrey results/cpp.jsonl 0.5,1,2,5 4   # alignment strengths, runs per value
python3 -m scripts.compare_cpp results/cpp.jsonl results/py.jsonl 4            # same values in Python, prints a table
python3 -m scripts.plot_comparison results/cpp.jsonl results/py.jsonl results/comparison.png
```

Comparison used in report 1: the alignment sweep of the paper's Fig 2 with the parameters of Table S1 (`--table-s1`: attack of 120 time units, attack rate 1/3), 40 C++ runs per alignment strength (about 45 min on 8 cores; `run_cpp.py` appends, so move the existing `report/data/cpp_sweep.jsonl` away first), against the Python sweep of `report/data/sweep_control.jsonl` (see above):

```bash
python3 -m scripts.run_cpp local/PredatorPrey report/data/cpp_sweep.jsonl 0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.1,1.2,1.3,1.4,1.5,1.6 40 --table-s1
python3 -m scripts.validate_cpp     # Welch test per alignment strength against the C++ code
```

C++ runs cannot be reproduced because the seed comes from the clock, so we compare means instead.

## Team (Group F)

| Name | GitHub |
|------|--------|
| Mathieu Bonnet | [@mathieusharp](https://github.com/mathieusharp) |
| Loup Benois | [@loulliam](https://github.com/loulliam) |
| Alexandre Peret | [@Elysios05](https://github.com/Elysios05) |
