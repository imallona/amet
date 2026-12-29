# Flags

```
amet --help
```

| Flag | Default | |
|---|---|---|
| `--genome` | | Reference FASTA |
| `--cpg-reference` | | CpG table instead of a FASTA |
| `--cells` | | Cell table |
| `--features` | | BED, repeatable |
| `--output-prefix` | | |
| `--build-cpg-only` | off | Write the CpG index and exit |
| `--group-column` | `group` | |
| `--meth-call-threshold` | `0` | Methylated above this fraction |
| `--min-reads-per-cpg` | `1` | |
| `--min-cpgs-per-feature` | `5` | Per cell |
| `--min-pairs-per-feature` | `10` | Neighbouring CpG pairs per cell |
| `--min-cells-per-group` | `10` | For `jsd` |
| `--i-max-lag` | `3` | Largest lag of `i_total` |
| `--max-pair-distance` | `0`, off | Nucleotides |
| `--threads` | `0`, all | |
