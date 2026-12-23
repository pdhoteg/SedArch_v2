# Beach-fed coastal dune field: fetch-limited supply

**Setting.** An onshore west wind of 8.5 m/s at 10 m blows over a dry beach of loose sand, 60 m wide, for 3 years in steps of 0.1 a; the sand moves as slabs (Werner 1995: slab height 1/3 of the 1 m cell, hops of 5 cells, laid with probability 0.6 on sand and 0.4 on bare ground, shadow 15 degrees, repose 30 degrees, open edges) at the saturated flux of Duran et al. (2011). The beach is lifted down to the water table, 0.3 m above sea level. Near the water the flux is fetch limited: a slab is lifted with probability sin(pi/2 F/Fc) at a fetch F from the swash line, Fc = 30 m, measured for 8.5 m/s on a dry beach (Davidson-Arnott and Law 1990, through Bauer and Davidson-Arnott 2003, Fig. 2) ([paleoEnvironment.aeolian] critical_fetch). Each step is classed by its environment.

**Nearest analog.** Foredunes and transverse dunes fed by a sandy beach (Bauer and Davidson-Arnott 2003; Delgado-Fernandez 2010): the beach is the source, the fetch from the swash line limits its supply.

**What to check.** The fetch limit: in 3 years the beach is lowered 1.76 m within the critical fetch (30 m) of the swash line and 2.76 m in the next 30 m, a ratio of 0.64, the mean of sin(pi/2 F/Fc) over 0-Fc (2/pi; Bauer and Davidson-Arnott 2003, eq. 2a). The dunes cover 11 % of the grid, up to 2 m high, and their sand reaches 148 m from the swash line; the wind-laid sand on the damp plain behind the beach is sand sheet.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/84_beach_fed_dune_field/run.toml
```

The result is written to `examples/84_beach_fed_dune_field/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 84_beach_fed_dune_field` prints the measures to compare with the analog.
