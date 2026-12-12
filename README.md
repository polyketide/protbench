# protbench

[![ci](https://github.com/polyketide/protbench/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/protbench/actions/workflows/ci.yml) [![webapp](https://img.shields.io/badge/Web_App-Live_(Zero--Install_·_EN%2F日本語)-2563eb)](https://polyketide.github.io/protbench/)

Zero-dependency bench toolkit for protein engineering and purification: **sequence biophysical preflight**,
**A280 / cofactor-aware concentration and aliquot planning**, and **pure-Python Sanger `.ab1` trace QC
and repeat-linker verification**.

**Standard library only.** Runs on bare Python >= 3.10 with nothing else installed (verified by an AST
import test in CI). All execution is local and offline; unpublished protein sequences and sequencing
traces never leave the machine.

![protbench preflight charge curve and Sanger Q20 window collapse detection](examples/preflight_and_sanger.svg)

*Generated offline by `protbench.plot.write_overview_svg()` with zero external plotting dependencies.*

## Quick Demo (Input → Command → Output)

| Step | Clickable sample file(s) | Format & contents |
| :--- | :--- | :--- |
| **Input** | [`examples/demo/ecfabg_his6.fasta`](examples/demo/ecfabg_his6.fasta) · [`examples/demo/clone_A01.ab1`](examples/demo/clone_A01.ab1) | Public `EcFabG-His6` construct FASTA and binary ABIF Sanger `.ab1` chromatogram trace |
| **Runner** | [`examples/demo/run_demo.sh`](examples/demo/run_demo.sh) | Reproducible preflight & Sanger QC script |
| **Output** | [`examples/demo/preflight_output.json`](examples/demo/preflight_output.json) · [`examples/demo/sanger_qc_output.json`](examples/demo/sanger_qc_output.json) | MW, Pace `ε280`, Bjellqvist `pI`, liability/buffer report, plus contiguous Phred `Q20` window & secondary-peak QC |

```bash
protbench preflight --seq examples/demo/ecfabg_his6.fasta > examples/demo/preflight_output.json
protbench ab1 examples/demo/clone_A01.ab1 > examples/demo/sanger_qc_output.json
```

![protbench CLI terminal run screenshot](examples/demo/terminal_demo.png)


### Interactive HTML: Choose Mode A (Browser) or Mode B (CLI `--html`)

- **Mode A (Zero-Install Browser App)**: **[▶ Open Live Web App (`https://polyketide.github.io/protbench/`)](https://polyketide.github.io/protbench/)** — runs the unmodified Python stdlib package locally in your browser via WebAssembly (`EN / 日本語` toggle, `0` bytes uploaded to any server, one-click offline `.html` export).
- **Mode B (Offline Single-File HTML from CLI)**: generate a zero-CDN standalone interactive file ([`examples/demo/sanger_qc_report.html`](examples/demo/sanger_qc_report.html)) for local review or automated pipelines:

```bash
protbench ab1 examples/demo/clone_A01.ab1 --html examples/demo/sanger_qc_report.html
```

![protbench interactive browser web app preview](examples/demo/webapp_preview.png)

## Modules

| Module | What it does | Failure modes it refuses or flags |
| :--- | :--- | :--- |
| `protbench.preflight` | MW, Pace `ε280`, Bjellqvist `pI`, net charge vs. pH grid, Kyte–Doolittle GRAVY, Ikai aliphatic index, 11-aa charge patches, chemical/glyc liability motifs, buffer pH starting guide | Near-neutral `pI` aggregation zone (`6.0–8.5`), Cys redox requirements, positive GRAVY hydrophobicity |
| `protbench.conc` | Aqueous & 6 M GdnHCl Pace (1995) `ε280`, A280 / NanoDrop BSA-mode conversion, chromophore bias flags (`PLP`, `flavin`, `heme`, `P450`), stock/diluent aliquot planner | Refuses `ε280 = 0`, negative/NaN readings, multi-record FASTA, upward dilution (`target > stock`), negative dead volume; strips FASTA headers before counting residues |
| `protbench.sanger` | Pure-stdlib ABIF binary `.ab1` parser (`PBAS`/`PCON`/`DATA1..4`/`DATA9..12`), contiguous `Q20` & `ST_span` trust windows, 5-tier physical trajectory & loading classifier, direct `.zip` batch triage, GenBank/SnapGene/FASTA construct alignment (`ab1_assess`), flank-anchored `(GGGGS)xN` repeat-linker check, `.zip`/`.fasta`/`.seq` parity | Internal `Q40/Q3/Q40` drops split `Q20`; `sec_is_neighbor` separates adjacent-base bleed from true mixed clones; `zero_pcon_strong_trace` prevents dropping high-RFU traces with all-zero `PCON`; non-multiple-of-15-bp junction slips flagged `AMBIGUOUS` |

## Install & verify

```bash
pip install git+https://github.com/polyketide/protbench
protbench --selftest
```

## CLI examples

```bash
# Sequence biophysical preflight before purification
protbench preflight --seq "MHHHHHHSSGLVPRGSHMGK..."

# Convert a NanoDrop BSA-mode reading with chromophore warning
protbench conc --seq protein.fasta --reading 1.24 --mode bsa --chromophore plp

# Plan 10 x 50 uL aliquots at 2 mg/mL from an 8.5 mg/mL stock with 50 uL dead volume
protbench aliquot --current 8.5 --target 2.0 --n 10 --vol 50 --dead 50

# Triage a folder or .zip archive of Sanger .ab1 traces offline (no Biopython needed)
protbench ab1 ./sanger_run/
protbench ab1 ./sanger_batch.zip

# Align reads against FASTA / GenBank (.gb) / SnapGene (.dna) constructs & call CDS codon diffs
protbench assess ./sanger_batch.zip --refs construct.gb

# Flank-anchored repeat-linker verification (immune to repeat phase-slip)
protbench linker ./sanger_batch.zip --construct fusion_construct.gb

# Verify .zip-vs-folder SHA-256 parity or .ab1 vs paired .fasta/.seq basecalls
protbench parity ./sanger_batch.zip ./unpacked_folder/
protbench parity ./sanger_batch.zip
```

## Python usage

```python
from protbench import (
    ab1_assess,
    ab1_companion_parity,
    ab1_linker_check,
    aliquot_plan,
    conc_from_reading,
    preflight_sequence,
)

pf = preflight_sequence("MDDDDEEEAAAKW" * 4)
print(pf["pI"], pf["buffer_recommendation"])

conc = conc_from_reading("MDDDDEEEAAAKW" * 4, reading=0.85, mode="a280", dilution=2.0)
plan = aliquot_plan(conc["mg_per_mL"], target=1.0, n_aliquots=6, volume_each=50.0, dead_volume_uL=25.0)
```

## License

MIT. See [LICENSE](LICENSE).
