# Open a result file

Each file in this folder is an ordinary zip file saved without an extension.
It holds one SedArch result, `<case>.gridb` (about 370 MB unpacked).

1. Download the file: open it on GitHub and choose "Download raw file".
2. Add `.zip` to the end of the full name. For example,
   `9_p300` becomes `9_p300.zip`.
3. Unpack it by double-clicking (macOS) or with "Extract All" (Windows).

Or, on macOS and Linux, without renaming:

```bash
unzip 9_p300
```

or, on any system with Python:

```bash
python -m zipfile -e 9_p300 .
```

Then look at the result, from the `SedArch_Python_GUI_v2` folder:

```bash
python sedarch_check.py 9_p300.gridb --png summary.png
```
