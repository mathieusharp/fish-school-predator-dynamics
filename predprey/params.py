"""Model parameters.

Default values are those of the original code (SwarmDynByPy.get_base_params
in https://github.com/PaPeK/PredatorPrey). The C++ name is given when it differs.
"""

from dataclasses import dataclass

import numpy as np


@dataclass
class Params:
    # simulation
    dim: int = 2  # 2 as in the paper, or 3 (issue #10)
    N: int = 400
    dt: float = 0.02
    output: float = 0.2  # time between two recorded frames
    pred_time: float = 200.0  # equilibration before the predator appears
    attack_time: float = 60.0  # C++: record_time
    min_cluster: float = 0.9  # restart if the largest cluster is smaller (fraction of N)
    max_restarts: int = 3  # C++: maxiter
    control: bool = False  # also attack a non-fleeing copy of the school (C++: dummy, issue #4)

    # prey
    speed0: float = 1.0
    Dphi: float = 0.5  # angular noise
    rep_range: float = 1.0
    rep_strength: float = 2.0
    rep_steepness: float = -2.0
    alg_strength: float = 2.0  # mean alignment strength of the population
    alg_sigma: float = 0.075  # C++: pava_sig, spread of alg_strength between prey
    flee_strength: float = 4.0
    cpp_neighbour_count: bool = (
        True  # False: average over all neighbours, as in Eq 2 of the paper (issue #2). 2D only
    )

    # predator
    pred_speed: float = 2.0  # C++: pred_speed0
    pred_strength: float = 2.0
    pred_angle: float = np.pi  # attack angle relative to the school heading
    pred_angle_noise: float = 3.0  # C++ passes pi through "%d", so the real value is 3
    pred_radius: float = 4.5  # initial distance to the school
    pred_memory: float = 1.0  # C++: pred_memo_t, time over which the school heading is averaged
    kill_range: float = 3.0
    kill_rate: float = 1.0
    # confusion (issue #11), after Eq 3 of Olson et al. (2013). 0: original predator. Otherwise
    # the catch probability of a prey is divided by the number of prey in front of the predator
    # within this distance of it, the prey itself included
    confusion_range: float = 0.0

    # surface (3D only, issue #14)
    surface: bool = False  # sea surface above the school during the attack
    surface_depth: float = 2.0  # from the highest prey to the surface when the predator appears
    pred_below: bool = False  # with a surface: the predator attacks from straight below

    # shepherd (after Strombom et al., 2014), see shepherd.py
    shepherd: bool = True  # False: control school, the prey do not see the shepherd
    shep_speed: float = 2.0  # maximum speed, same as the predator; it can slow down
    # distance it keeps to the prey it sees. Too close, the school opens around it and splits
    # (always at 5, sometimes at 15)
    shep_distance: float = 22.0
    # it goes back and forth between the two sides of the school, this angle away from straight behind
    # (0: stays behind). Pushed from behind only, the school spreads into a line across its path
    shep_weave: float = np.pi / 3
    # 3D: it turns around the school instead, and aims at its ends one after the other, each
    # shep_turn further around the push. 144 degrees: 5 ends, visited as when drawing a star
    # (Paranjape et al., 2018, use 5 points). With only two opposite ends, the school splits
    shep_turn: float = np.deg2rad(144)
    shep_distance_3d: float = 30.0  # at 22, an ordered school stretches into a line
    shep_weave_3d: float = np.pi / 4
    target_distance: float = 100.0  # from the center of the school when the shepherd appears
    target_angle: float = np.pi / 2  # direction of the target relative to the school heading
    target_radius: float = 10.0
    track: bool = False  # follow a running track (two straights, two half circles), not one target
    track_straight: float = 80.0
    track_radius: float = 40.0
    track_width: float = 15.0  # half-width of the lane
    track_ahead: float = 35.0  # the shepherd aims this far ahead of the prey it sees
    track_laps: float = 1.0
    shep_time: float = 300.0  # the run stops earlier if the school center reaches the target

    # clusters
    cludist: float = 6.0  # two prey closer than this are in the same cluster

    @property
    def pred_circle_radius(self):
        # C++: predcirclerad, the predator switches to hunting when prey are this close
        return 3 * self.kill_range
