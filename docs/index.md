# amet

Methylation heterogeneity within and across single cells.

## Install

Needs Rust.

```
git clone https://github.com/imallona/amet && cd amet/method
cargo build --release
```

## Score

One row per cell and feature.

```
target/release/amet --genome mm10.fa --cells cells.tsv \
    --features promoters.bed --output-prefix run1
```

## Cells

A table with one line per cell.

```
cell_id	group	path
c1	young	c1.cov.gz
c2	old	c2.cov.gz
```

## Formats

Read from the file name or `format`.

| `format` | File name | Columns |
|---|---|---|
| `allc` | default | chr, pos, strand, context, mc, cov, flag |
| `cov` | `*.cov.*` | chr, start, end, percentage, methylated, unmethylated |
| `bismark` | `*.bismark.*`, `*.singlec.*` | Bismark singleC, with header |
| `scnmt` | `*.cpg_level.*`, `*.scnmt.*` | chr, pos, met_reads, nonmet_reads, rate |

## Several feature sets

One pass over the cells.

```
target/release/amet --genome mm10.fa --cells cells.tsv \
    --features promoters.bed --features windows.bed --output-prefix run1
```

## CpG index

Built once, next to the FASTA.

```
target/release/amet --genome mm10.fa --build-cpg-only
```
