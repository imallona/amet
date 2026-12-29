# amet

Within-cell and across-cell DNA methylation heterogeneity from single-cell data.

## TL;DR

```
git clone https://github.com/imallona/amet && cd amet/method
cargo build --release

target/release/amet \
  --genome mm10.fa \
  --cells cells.tsv \
  --features promoters.bed \
  --output-prefix run1
```

Documentation: <https://imallona.github.io/amet/>.

The simulations and dataset analyses are in [imallona/amet_analysis](https://github.com/imallona/amet_analysis) (private).

## Contact

izaskun dot mallona dot work at gmail.com

## License

GPL-3.0-or-later
