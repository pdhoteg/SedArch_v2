# Chamoli 2021: boulders and flood section

On 7 February 2021 a rock and ice avalanche in the Ronti Gad valley
(Uttarakhand, India) became a debris flow and flood. It carried boulders
of more than 20 m at a front speed of 12-25 m/s (Shugar et al. 2021,
Science 373, 300-306).

## Run

    python -m sedarch.highEnergyEvents case_studies/chamoli_boulders/inverse.toml case_studies/chamoli_boulders/output/inverse.csv

The inputs and their sources are listed at the top of `inverse.toml`.

The outputs are:
- `output/inverse.csv`;
- `output/inverse_cases.csv`, with every threshold of the boulder;
- `output/inverse.log`, the printed results.

## Result

**20 m cube in water** (2650 kg/m3, assumed; drag 1.95, lift 0.178,
friction 0.7):

| measure | speed (m/s) |
|---|---|
| sliding | 14.78 |
| rolling (overturning) | 17.44 |
| lifting | 60.31 |
| Nott (2003) | 17.44 |

- All the thresholds except lifting lie inside the observed front speed of
  12-25 m/s.
- The flow depth for rolling is 22.3 m at Froude 1.
- Chamoli was a debris flow, whose higher density moves boulders at lower
  speeds, so this is a rough check only. The rolling value is the Shugar 2021 check of
  `validation/high_energy_benchmarks.py`.

**Flood section** (Pandey et al. 2022): Manning speed 23.88 m/s and
discharge 12,369 m3/s. The published values are 24.04 m/s and 12,448 m3/s,
so the speed is within 0.7 %. The paper's rounding is the likely cause of
the difference.

## The channel table

This case uses the `[[channel]]` table of the inverse tool. Given a slope, a
Manning n, and either a hydraulic radius (with an optional area) or a
discharge with a width, the table gives the speed and either the discharge
or the depth.
