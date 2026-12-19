# Open a result file

Each file in this folder is an ordinary zip file saved without an extension.
It holds one SedArch result, `<case>.gridb` (110-480 MB unpacked).

1. Download the file: open it on GitHub and choose "Download raw file".
2. Add `.zip` to the end of the full name. Keep any `.67` in the name:
   `s60_m3_flat_H6.67` becomes `s60_m3_flat_H6.67.zip`.
3. Unpack it by double-clicking (macOS) or with "Extract All" (Windows).

Or, on macOS and Linux, without renaming:

```bash
unzip s60_m3_flat_H6.67
```

or, on any system with Python:

```bash
python -m zipfile -e s60_m3_flat_H6.67 .
```

Then look at the result, from the `SedArch_Python_GUI_v2` folder:

```bash
python sedarch_check.py s60_m3_flat_H6.67.gridb --png summary.png
```
