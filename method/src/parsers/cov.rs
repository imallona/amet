//! Bismark coverage format (`bismark2bedGraph`, `.cov`).
//!
//! No header. Columns: chr, start, end, methylation percentage, methylated count,
//! unmethylated count. start is the 1-based position of the cytosine, on either
//! strand, and the file carries no strand column. The CpG reference decides it:
//! start - 1 is a CpG start for a + strand C, start - 2 for a - strand C. Rows
//! that match neither are dropped. Counts of the two strands are summed.

use crate::MethCall;
use crate::error::{AmetError, Result};
use crate::io::open_read;
use crate::reference::CpgReference;
use std::collections::BTreeMap;
use std::io::BufRead;
use std::path::Path;

pub fn read(path: &Path, reference: &CpgReference) -> Result<Vec<MethCall>> {
    let reader = open_read(path)?;
    let mut merged: BTreeMap<(u32, u64), (u32, u32)> = BTreeMap::new();

    for (i, line) in reader.lines().enumerate() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with("track") {
            continue;
        }
        let fields: Vec<&str> = trimmed.split('\t').collect();
        if fields.len() < 6 {
            continue;
        }
        let Some(chrom_id) = reference.chrom_id(fields[0]) else {
            continue;
        };
        let parse_error = |msg: &str| AmetError::Parse {
            file: path.display().to_string(),
            line: i + 1,
            msg: msg.to_string(),
        };
        let pos_1based: u64 = fields[1]
            .parse()
            .map_err(|_| parse_error("start is not an integer"))?;
        let met: u32 = fields[4]
            .parse()
            .map_err(|_| parse_error("methylated count is not an integer"))?;
        let unmet: u32 = fields[5]
            .parse()
            .map_err(|_| parse_error("unmethylated count is not an integer"))?;

        let cpg_start = [1u64, 2]
            .into_iter()
            .filter_map(|offset| pos_1based.checked_sub(offset))
            .find(|&start| reference.contains(chrom_id, start));
        if let Some(start) = cpg_start {
            let entry = merged.entry((chrom_id, start)).or_insert((0, 0));
            entry.0 += met;
            entry.1 += met + unmet;
        }
    }

    Ok(merged
        .into_iter()
        .map(|((chrom_id, pos), (m, t))| MethCall {
            chrom_id,
            pos,
            m,
            t,
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    fn make_ref() -> CpgReference {
        CpgReference {
            chrom_names: vec!["chr1".into()],
            chrom_id_of: [("chr1".into(), 0u32), ("1".into(), 0u32)]
                .into_iter()
                .collect(),
            positions: vec![vec![8, 18, 28]],
        }
    }

    fn write(content: &str) -> NamedTempFile {
        let mut f = NamedTempFile::new().unwrap();
        write!(f, "{}", content).unwrap();
        f.flush().unwrap();
        f
    }

    #[test]
    fn strands_merge_onto_the_cpg_start() {
        // CpG at 0-based 8: + strand C at 1-based 9, - strand C at 1-based 10.
        let f = write("1\t9\t9\t100\t2\t0\n1\t10\t10\t0\t0\t1\n1\t19\t19\t0\t0\t3\n");
        let calls = read(f.path(), &make_ref()).unwrap();
        assert_eq!(calls.len(), 2);
        assert_eq!((calls[0].pos, calls[0].m, calls[0].t), (8, 2, 3));
        assert_eq!((calls[1].pos, calls[1].m, calls[1].t), (18, 0, 3));
    }

    #[test]
    fn non_cpg_rows_and_unknown_chromosomes_are_dropped() {
        let f = write("1\t15\t15\t100\t1\t0\nMT\t9\t9\t100\t1\t0\n1\t30\t30\t100\t1\t0\n");
        let calls = read(f.path(), &make_ref()).unwrap();
        assert_eq!(calls.len(), 1);
        assert_eq!(calls[0].pos, 28);
    }

    #[test]
    fn non_integer_count_is_an_error() {
        let f = write("1\t9\t9\t100\tx\t0\n");
        assert!(read(f.path(), &make_ref()).is_err());
    }
}
