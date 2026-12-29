use clap::{ArgGroup, Parser};
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "amet")]
#[command(about = "Methylation heterogeneity within and across single cells", long_about = None)]
#[command(version)]
#[command(group(ArgGroup::new("cpgs").required(true).args(["genome", "cpg_reference"])))]
pub struct Cli {
    /// Manifest TSV: cell_id, group, path, optional format
    #[arg(long, value_name = "TSV", required_unless_present = "build_cpg_only")]
    pub cells: Option<PathBuf>,

    /// BED of non-overlapping features; repeatable, one output set each
    #[arg(
        long,
        value_name = "BED",
        action = clap::ArgAction::Append,
        required_unless_present = "build_cpg_only"
    )]
    pub features: Vec<PathBuf>,

    /// Reference FASTA, CpGs cached as <fasta>.cpg; exclusive with --cpg-reference
    #[arg(long, value_name = "FASTA")]
    pub genome: Option<PathBuf>,

    /// CpG TSV of chrom and 0-based pos; exclusive with --genome
    #[arg(long, value_name = "TSV")]
    pub cpg_reference: Option<PathBuf>,

    /// Output file prefix
    #[arg(
        long,
        value_name = "PREFIX",
        required_unless_present = "build_cpg_only"
    )]
    pub output_prefix: Option<PathBuf>,

    /// Build <fasta>.cpg and exit; requires --genome
    #[arg(long, requires = "genome", conflicts_with = "cpg_reference")]
    pub build_cpg_only: bool,

    /// Manifest column used as group
    #[arg(long, default_value = "group")]
    pub group_column: String,

    /// A CpG is methylated when m/t exceeds this fraction
    #[arg(long, default_value_t = 0.0)]
    pub meth_call_threshold: f64,

    /// Minimum reads for a CpG to count as observed
    #[arg(long, default_value_t = 1)]
    pub min_reads_per_cpg: u32,

    /// Minimum covered CpGs per (cell, feature)
    #[arg(long, default_value_t = 5)]
    pub min_cpgs_per_feature: u32,

    /// Minimum lag-1 CpG pairs per (cell, feature)
    #[arg(long, default_value_t = 10)]
    pub min_pairs_per_feature: u32,

    /// Minimum cells per (feature, group) to report JSD
    #[arg(long, default_value_t = 10)]
    pub min_cells_per_group: u32,

    /// Maximum CpG lag summed in I_total; at least 1
    #[arg(long, default_value_t = 3, value_parser = clap::value_parser!(u32).range(1..))]
    pub i_max_lag: u32,

    /// Maximum bp between paired CpGs; 0 means no cap
    #[arg(long, default_value_t = 0)]
    pub max_pair_distance: u64,

    /// Threads; 0 means all available
    #[arg(long, default_value_t = 0)]
    pub threads: usize,
}

impl Cli {
    pub fn parse_args() -> Self {
        Self::parse()
    }
}
