# Shelf sediment budget: volume of each grain class by process and step

**Setting.** A river and waves build a shelf through a 15 m fall and rise of sea level on a basinward-subsiding margin, with compaction; [budget] measures in every step how much of each grain class every process added to or took from the layers above the basement, and writes the table to budget.csv.

**Nearest analog.** sediment budgets of late Quaternary shelves through a sea-level cycle, such as the Gulf of Lions and the Adriatic shelf, where supply, shoreface erosion and compaction are weighed against each other.

**What to check.** 0.318 km3 of sediment added above the basement: the river 0.262 km3 (82 %), dispersion 0.045, the waves 0.014 (both take it from the old shelf), compaction -0.002; gravel 0.002, sand 0.129, mud 0.187 km3. The log ends with this table per process and class, and the sum of the processes equals the change of the grid between start and end. budget.csv has one row per step and process: the river adds 2 to 20 million m3 a step (0.153 km3 during the fall, 0.109 in the rise; it takes gravel away in steps 7, 27 and 30), the waves 0.012 km3 during the fall and 0.0025 in the rise, compaction takes about 0.07 million m3 a step. check_examples.py checks every row (all = the sum of the classes), the run totals against the log table (within the 4 decimals) and the classes against the final layers read from the result (thickness times grain fractions): these hold 0.315 km3, 1.1 % less, as a node eroded below its last surface and filled again within one step keeps a layer that the surfaces written at the step ends do not show. budget.png shows the change of each process per step and the cumulative change of each class with sea level. The numbers are those of double precision; with SEDARCH_PRECISION=32 they differ a little.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/58_shelf_sediment_budget/run.toml
```

The result is written to `examples/58_shelf_sediment_budget/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 58_shelf_sediment_budget` prints the measures to compare with the analog.
