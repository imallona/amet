# Changelog

Notable changes to amet. Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/);
versioning: [SemVer](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.2.0] - 2026-12-29

- `i_total` and `jsd` are corrected for sampling bias.
- New columns `i_norm` and `jsd_norm`.
- `--min-pairs-per-feature` sets the lag-1 pairs a cell needs.
- Bismark coverage files are read.
- Documentation is at <https://imallona.github.io/amet/>.

## [0.1.1] - 2026-05-15

- `--features` takes several BEDs, with one output set each.
- Cells are scored in parallel and written as they finish.
- Pair counting costs scale with observed CpGs.
- `--i-max-lag 0` is rejected.

## [0.1.0]

- Scores `i_total` and `jsd`.
- Reads allc, scNMT and Bismark singleC files.
