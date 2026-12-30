# Fixed-clock trait-conditioned boids: completed negative increment

Run [52672627219](https://github.com/zuizui0223/suiiki/actions/runs/52672627219), commit 2701c5b849246e5b4a8d5004741a56cc535e186b, artifact fish-trait-clock (18209006309). Eight simulation shards and score job succeeded. Pinned boids kernel 7d9ab71908c8277173ca9a9456b4fea6948fc5fd.

## Design and coverage

1753 network quarters on paired fish support; 21036 simulations. 7,826 loss records in 49 blocks; 6,357 historical-pool reappearance records in 47 blocks. Two seeds, fixed 12 ticks/month, 4 versus 12 movement decisions/month, hypothetical not calibrated speeds. High budget reproduces original boids trajectory counts in fixture test. Spatial null preserves root, initial states, monthly water amounts and per-reach missingness. Niche score is per-clock heldout individual log score relative to pooled usage, not field niche measurement.

## Simulation means, actual memory/social policy

| Budget | km/month/agent | Final root fraction | Final activity | Niche score |
|---|---:|---:|---:|---:|
| 4 | 0.320064 | 0.069331 | 0.878684 | 0.943769 |
| 12 | 0.605657 | 0.061634 | 0.878898 | 0.834442 |

## Matched trait mapping versus strong graph comparator

Block-equal Brier gain is baseline error minus candidate error. Positive favors boids. Same support, both deterministic graph budgets and trait interactions in comparator.

| Endpoint | Holdout | Region | Blocks | Gain | 95% block bootstrap interval |
|---|---|---|---:|---:|---|
| loss | river_block | ALL | 49 | -0.0000877 | -0.0010062 to 0.0007265 |
| loss | river_block | Palearctic | 33 | 0.0004358 | -0.0002570 to 0.0011569 |
| loss | river_block | Nearctic | 10 | -0.0005099 | -0.0025887 to 0.0020189 |
| loss | source | ALL | 18 | -0.0002340 | -0.0010062 to 0.0005180 |
| loss | species_name | ALL | 163 | 0.0001275 | -0.0009327 to 0.0012367 |
| loss | realm | Palearctic | 33 | -0.0039000 | -0.0085733 to -0.0003510 |
| loss | realm | Nearctic | 10 | -0.0009254 | -0.0035020 to 0.0016167 |
| reappear | river_block | ALL | 47 | -0.0008726 | -0.0029347 to 0.0011093 |
| reappear | river_block | Palearctic | 33 | 0.0000300 | -0.0021786 to 0.0020201 |
| reappear | river_block | Nearctic | 9 | -0.0026883 | insufficient blocks |
| reappear | source | ALL | 18 | -0.0010355 | -0.0030291 to 0.0003809 |
| reappear | species_name | ALL | 161 | -0.0006029 | -0.0025277 to 0.0010280 |
| reappear | realm | Palearctic | 33 | 0.0004557 | -0.0040168 to 0.0048742 |
| reappear | realm | Nearctic | 9 | -0.0088799 | insufficient blocks |

No supported increment over graph. Reappearance matched versus swapped, uniform, neutral and spatial controls all have basin intervals crossing zero. Strict Palearctic loss transfer is adverse. Inactivity is not death; reappearance is not proven recolonization. Earlier migration × graph reappearance signal remains separate.

## Next gate

Use independently observed donor presences in neighboring co-surveyed sites before target outcomes, with reach IDs in target networks and common protocols. Compare donor pool and Euclidean distance, static graph distance, chronological access, then donor-initialized agents. Report eligibility before fitting; hold out river blocks/projects. Do not treat missing donor surveys as true absences or tune the mobility mapping on current test outcomes.
