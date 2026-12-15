# HLA PCR Match

[![CI](https://github.com/pmpcosta/hla-pcr-match/actions/workflows/ci.yml/badge.svg)](https://github.com/pmpcosta/hla-pcr-match/actions/workflows/ci.yml)
[![Latest release](https://img.shields.io/github/v/release/pmpcosta/hla-pcr-match)](https://github.com/pmpcosta/hla-pcr-match/releases/latest)
[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

HLA PCR Match is a desktop app for comparing PCR primers against the IPD-IMGT/HLA allele database or a local FASTA file. Review predicted matches, inspect mismatches, and see which alleles were missed. Once a database is available locally, you can work offline.

## Download

Choose an archive from the [latest GitHub release](https://github.com/pmpcosta/hla-pcr-match/releases/latest). Extract it before running the application.

| Platform | Archive | Application |
| --- | --- | --- |
| Windows x64 | `hla-pcr-match-windows-x86_64.zip` | `hla-pcr-match.exe` |
| macOS on Apple silicon | `hla-pcr-match-macos-aarch64.tar.gz` | `hla-pcr-match` |
| Linux x64 | `hla-pcr-match-linux-x86_64.tar.gz` | `hla-pcr-match` |

## What's new in 0.2.0

- [Results dashboard](#explore-results) — Click a coverage or missed-allele bar to open the corresponding results.
- [Export options](#export-results) — Save all, visible, or checked rows. Excel workbooks include filters and frozen headers. Matched-hit tables show mismatched bases in lowercase.
- [Run history](#save-and-compare-runs) — Save named runs, reopen them offline, and compare two runs side by side.

## Get started

1. Choose **Download IMGT/HLA** and download the CDS database for the built-in example. The app caches downloads locally. For your own data, choose **Open FASTA** and select a `.fasta`, `.fa`, `.fna`, or ZIP file containing FASTA data.
2. Click **Example** to load the sample HLA-A query, or enter your own forward and reverse primers. The example switches to the IMGT/HLA CDS database.
3. Click **Submit** or press **Ctrl+Enter** (**Cmd+Enter** on macOS).
4. Select a match to inspect its binding sites, or open **Results dashboard** for an overview.

### Search settings

The form follows the [IPD-MHC Primer Match](https://www.ebi.ac.uk/ipd/mhc/primer/match/) layout.

| Field | How it works |
| --- | --- |
| Specific sequences required | Enter loci, alleles, or accessions separated by commas or newlines. Examples include `HLA-A`, `DRB1*15:01`, and `HLA:HLA00001`. Leave blank to search all records. |
| Forward and reverse primers | Accept IUPAC ambiguity codes and optional `5'-` and `-3'` wrappers. The form shows length, degeneracy, and a reverse-complement preview. |
| Type | Choose CDS for coding sequences or Genomic for sequences that include introns and untranslated regions. |
| End Identity | Number of bases at each primer’s 3′ end that must match. Default is `3`. |
| Max mismatches | Maximum mismatches across each primer. Default is `3`. |
| Flip reverse | **Yes** by default. Enter the reverse primer in 5′ to 3′ order and the app reverse-complements it for the search. |
| Product Size | Minimum and maximum product length in base pairs. Set either bound to `-1` to leave it open. |

## Explore results

**Matches** lists one row per reported amplicon. One allele can have multiple rows, so the amplicon count can exceed the number of matched alleles. Coordinates are zero-based, with an inclusive start and exclusive end. The alignment inspector highlights mismatches in red and the end-identity region in green. Use **Copy Amplicon DNA** to copy the selected sequence.

**Locus Coverage** shows the share of searched alleles with at least one match at each locus. **Missed Alleles** shows whether one or both primers failed to bind, the sites were in the wrong order, or the product fell outside the size limits.

**Results dashboard** summarizes the full run. Selecting a bar replaces the current filters. A locus bar filters by exact locus. A reason bar filters only **Missed Alleles**. Use **Clear chart filter** to remove the chart selection.

The app reports up to 64 amplicons per allele and warns when results are truncated. If you change the inputs or database after a search, a warning reminds you that the displayed results and exports still belong to the previous run.

## Export results

| Menu | Rows included |
| --- | --- |
| **Export** | All rows for the chosen output, regardless of filters |
| **Export visible** | All rows matching the active table’s filters, including rows outside the viewport, in the current sort order |
| **Export checked** | Only checked rows that still match the active filters, in the current sort order |

Checking rows for export is independent of selecting a match for the alignment inspector.

| Output | Formats |
| --- | --- |
| Matched Hits | CSV, TSV, Excel (.xlsx) |
| Missed Alleles | CSV, Excel (.xlsx) |
| Locus Coverage | CSV, Excel (.xlsx) |
| Amplicon Sequences | FASTA |

In matched-hit tables, lowercase letters in `FwdTemplate` and `RevTemplate` identify mismatched template bases. Both columns follow the sense strand. FASTA exports preserve the sequence without mismatch annotations.

## Save and compare runs

1. Open **Run history**, enter a name, and click **Save displayed results**.
2. Check two saved runs to compare database sources, settings, totals, and per-locus results. Differences appear in bold.
3. Choose **Reopen** to restore the saved settings and results. The saved database opens as a local snapshot, leaving the download cache intact.

**Storage and privacy** — Each snapshot includes the entire database, inputs, and results. Files are compressed and stored locally without encryption. The history window shows the storage folder. Use **Delete** and **Confirm delete** to remove a saved run.

## Build from source

Use the current stable Rust toolchain with Cargo. On Debian or Ubuntu, install the GUI development packages first.

```bash
sudo apt-get update
sudo apt-get install -y \
  libgtk-3-dev libxcb-render0-dev libxcb-shape0-dev libxcb-xfixes0-dev \
  libxkbcommon-dev libxkbcommon-x11-0
```

From the repository root, run the tests and build the application.

```bash
cargo test --locked
cargo build --release --locked
```

The executable is in `target/release/`. To run the same formatting and lint checks as CI, use the following commands.

```bash
cargo fmt --all -- --check
cargo clippy --all-targets --locked -- -D warnings
```

## Data attribution

The app downloads human HLA sequences from the [ANHIG/IMGTHLA GitHub mirror](https://github.com/ANHIG/IMGTHLA) of the [IPD-IMGT/HLA Database](https://www.ebi.ac.uk/ipd/imgt/hla/), maintained by the Anthony Nolan HLA Informatics Group and EMBL-EBI. Please cite IPD-IMGT/HLA when using its data in publications.

## License

Licensed under the [Apache License, Version 2.0](LICENSE).
