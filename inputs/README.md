# Paper inputs

The six merged ROOT files for the two-energy analysis note are hosted on [CERNBox](https://cernbox.cern.ch/s/UHPvC04xj29cxrp). The three 9×275 files supply the paper figures. `paper_inputs.csv` lists each path, byte count and SHA-256 digest, along with the generated row count and reconstruction modes.

From the repository root, choose a destination with at least 1.5 GiB free and run:

```sh
python3 inputs/fetch_paper_inputs.py work/paper-inputs
```

The script keeps the three state directories (`Upsilon1S`, `Upsilon2S` and `Upsilon3S`) under `work/paper-inputs`. Each file downloads in chunks to a temporary file in its destination directory and is installed only after its size and checksum match the manifest. Running the command again skips verified files and restarts incomplete downloads. If an existing file fails verification, move it aside before retrying. The destination filesystem must support hard links.

To check an existing copy entirely offline, run:

```sh
python3 inputs/fetch_paper_inputs.py work/paper-inputs --check-only
```

A nonzero exit status indicates that at least one file is missing, invalid or could not be downloaded.

## Bethe–Heitler continuum RECO

The `ddvcs-ee-bh-1M` production contains six exclusive dielectron background samples. Select one beam configuration (`9x130`, `9x275-hiacc`, or `9x275-hidiv`) and one electron helicity (`hplus` or `hminus`). This command writes a four-file pilot list with one XRootD URL per line.

```sh
python3 inputs/list_bh_files.py --setting 9x130 --helicity hplus --max-files 4 > bh-hplus.txt
```

Omit `--max-files` to list all 1,000 files for the sample. Listing works offline. The six lists reproduce the relative paths in the 11 December 2026 inventory, including the four-digit chunk numbers 0000–0999. The script checks the complete ordered path list against its archived digest before emitting any URLs. The upstream inventory also gives each file’s byte size. [Pinned source inventory](https://github.com/rahmans1/upsilon-analysis-example/blob/a0c813844eaf9a3bfa6b14377bf536cb33c4b665/lists/ddvcs-ee-bh-1M.files.txt.gz)
