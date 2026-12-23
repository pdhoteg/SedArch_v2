# Synthetic seismic margin: a shelf-margin delta seen in seismic and wells

**Setting.** Sandy-muddy delta building out over a shelf edge into 90 m of water, on a margin sinking basinward (0 to 0.6 m/ka), through two 60 m sea-level cycles; after the run the deposits are turned into velocity and density, a high-resolution seismic dip line and strike line (SEG-Y) and three wells (LAS).

**Nearest analog.** high-resolution seismic of the Late Quaternary shelf-margin wedges of the Gulf of Lions (Rhone shelf).

**What to check.** The delta bypasses the shelf (5 m at W1_shelf) and builds a wedge of up to 53 m at the shelf margin (1.2 km3, 29 % sand); where the river enters (x = 0-1 km) a sandy fan piles up to about 90 m above the plain. In seismic.png the dip line shows the sea floor, clinoforms dipping basinward and downlapping onto the basement reflection between x = 10 and 15 km, and the strike line the mounded, overlapping lobes. Rock physics: the sea-floor muds (porosity 0.69) are slower than the water (1452 m/s, as measured in high-porosity clays), the sands 1740-1850 m/s; the sea-floor reflection is about +0.19 on mud and +0.37 on sand. W3_slope: 39.2 m of deposit in 51.0 ms (mean velocity 1537 m/s, mostly mud). The SEG-Y trace at each well matches the SYN log (r = 0.9999); velocity and density made again from the logged porosity and fractions agree within 0.02 % (the rounding of the log), and the trace made again from the logged impedance matches the SEG-Y trace (r = 0.994 to 0.999). With the 250 Hz wavelet (about 7 m wavelength in the sediment) beds thinner than a quarter wavelength (about 1.7 m) merge into one loop.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/52_synthetic_seismic_margin/run.toml
```

The result is written to `examples/52_synthetic_seismic_margin/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 52_synthetic_seismic_margin` prints the measures to compare with the analog.
