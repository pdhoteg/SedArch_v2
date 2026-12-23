# Gulf rift checkpoints: a long rift run written in four restartable parts

**Setting.** Two en-echelon normal faults that hard-link half way through the run, a river through the relay ramp and a footwall stream, waves from the east, compaction, flexure of the plate under the fill and water, facies and a synthetic well; [checkpoint] writes the full state every 15 steps (keep = "all"), and python -m sedarch --restart continues the run from any of them.

**Nearest analog.** the linked border faults and fan deltas of the Gulf of Corinth rift (Greece), simulated as long runs that are stopped and continued.

**What to check.** The run writes four checkpoints, result_15.ckpt to result_60.ckpt next to the result: the log names each with its size (85, 119, 153 and 187 MB: the state grows with the layers of every column). The model itself is a linked rift: the faults link at 50 ka (joined length 9.7 km) and speed up; 1.07 km3 of deposit, up to 93 m in the hanging walls, the plate bent down 0.7 to 1.5 m under it; facies: prodelta 60 %, basin mud 15 %, fan-delta front 14 % and top 7 % (net), net-to-gross 0.21, the largest sand body 85 % of the net. Restarting with python -m sedarch --restart examples/55_gulf_rift_checkpoints/output/result_30.ckpt examples/55_gulf_rift_checkpoints/run.toml cuts the result back to step 30 (20.8 of 48.5 MB; check_examples.py lists each checkpoint, its step and the part of the result written up to it) and runs steps 31 to 60 again: result and well log are the same bytes as the full run, from any of the four. With --set time.step_count=70 the step-60 checkpoint continues the run to 140 ka, the same bytes as a 70-step run. A restart is refused, with a message, when a parameter differs (e.g. --set flexure.elastic_thickness=4000), when the result file is not the one written up to the checkpoint, when the run is shorter than the checkpoint, when the checkpoint is damaged, and when a file the run reads has changed (the initial state differs).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/55_gulf_rift_checkpoints/run.toml
```

The result is written to `examples/55_gulf_rift_checkpoints/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 55_gulf_rift_checkpoints` prints the measures to compare with the analog.
