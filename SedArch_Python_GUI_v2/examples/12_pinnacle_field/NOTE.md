# Pinnacle field: isolated reefs on a drowning ramp

**Setting.** Fast relative rise, growth only where reef seeds exist.

**Nearest analog.** Silurian pinnacle reefs of the Michigan Basin; modern pinnacles of the South China Sea.

**What to check.** Steep-sided isolated build-ups that keep up with sea level while the ramp between them drowns and gets only thin mud.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/12_pinnacle_field/run.toml
```

The result is written to `examples/12_pinnacle_field/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 12_pinnacle_field` prints the measures to compare with the analog.
