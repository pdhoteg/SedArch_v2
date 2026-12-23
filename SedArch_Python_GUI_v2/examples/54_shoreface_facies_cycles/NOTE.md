# Shoreface facies cycles: facies, net-to-gross and sand bodies

**Setting.** A wave-influenced delta on a shelf through two 20 m sea-level cycles; [[facies]] rules (grain fractions, water depth at deposition, bed thickness) class every step's deposit as fluvial channel, floodplain, shoreface, offshore transition, shelf sand or offshore mud; channel, shoreface and shelf sands are net. The result maps net-to-gross and the part of the net in the largest connected sand body; three synthetic wells log the facies.

**Nearest analog.** regressive-transgressive shoreface cycles of the Upper Cretaceous Book Cliffs (Utah, USA) and the Late Quaternary Rhone shelf, where shoreface sands of each cycle are cut off from the next by transgressive mud.

**What to check.** 0.62 km3 of deposit, up to 15 m, as sea level falls to -15 m and rises to +5 m twice. The log gives the volume of each facies: offshore mud 0.37 km3 (60 %), shelf sand 0.10 (16 %), offshore transition 0.098 (16 %), shoreface 0.038 (6 %), fluvial channel 0.008 and floodplain 0.006 (1 % each); net 0.146 km3, net-to-gross 0.24. The net forms 2692 bodies, but only 5 hold 1 % of the net or more: the largest, 0.123 km3 (84 % of the net), joins the shoreface and shelf sands over the delta front and shelf from 5 to 15 km (CONNECTED_FRACTION near 1 there); the channel sands of the river course and the coast form separate small bodies, the next 0.005 km3 or less. In facies.png net-to-gross is highest along the river course and the mouth; the section shows thin shoreface tongues at 8-11 km and shelf sand beds at 10-15 km inside transition and mud; the wells log transition with thin shoreface beds (W1, 14 %), transition and mud with a 0.9 m shoreface bed (W2), and mud and transition between shelf sands at the top and the base (W3, 24 % shelf sand). check_examples.py classes the deposits again from the SED maps and water depth (96 % agree: SED holds the top layer of a step), finds the net within 0.9 % of NET_THICKNESS, joins the bodies again (2572, the largest 86 % of the net) and the same largest body as NET_BODY in 99.4 % of the layers.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/54_shoreface_facies_cycles/run.toml
```

The result is written to `examples/54_shoreface_facies_cycles/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 54_shoreface_facies_cycles` prints the measures to compare with the analog.
