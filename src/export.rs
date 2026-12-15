//! CSV, TSV, Excel, coverage summary, and amplicon FASTA export utilities.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use rust_xlsxwriter::{Format, Workbook, XlsxError};

use crate::iupac::{bases_match, encode_primer};
use crate::matcher::MatchResults;

struct Templates {
    forward: Vec<u8>,
    reverse: Vec<u8>,
}

impl Templates {
    fn new(results: &MatchResults) -> Self {
        Self {
            forward: encode_primer(&results.fwd_primer_used),
            reverse: encode_primer(&results.rev_motif_used),
        }
    }

    fn marked(&self, h: &crate::matcher::AmpliconHit) -> [String; 2] {
        [
            mark_mismatches(&h.fwd_template, &self.forward),
            mark_mismatches(&h.rev_template, &self.reverse),
        ]
    }
}

// Both templates and the recorded search motifs are in sense-strand order.
fn mark_mismatches(template: &str, masks: &[u8]) -> String {
    debug_assert_eq!(template.len(), masks.len());
    template
        .bytes()
        .zip(masks)
        .map(|(base, &mask)| {
            (if bases_match(base, mask) {
                base.to_ascii_uppercase()
            } else {
                base.to_ascii_lowercase()
            }) as char
        })
        .collect()
}

#[derive(Clone, Copy)]
pub enum Table {
    Hits,
    Missed,
    Coverage,
}

impl Table {
    fn headers(self) -> &'static [&'static str] {
        match self {
            Self::Hits => &[
                "Allele",
                "Accession",
                "Locus",
                "Start",
                "End",
                "Length",
                "FwdMismatches",
                "RevMismatches",
                "TotalMismatches",
                "FwdTemplate",
                "RevTemplate",
            ],
            Self::Missed => &[
                "Allele",
                "Accession",
                "Locus",
                "Reason",
                "FwdBindingSites",
                "RevBindingSites",
            ],
            Self::Coverage => &[
                "Locus",
                "MatchedAlleles",
                "MissedAlleles",
                "TotalAlleles",
                "CoveragePct",
            ],
        }
    }
}

fn workbook(
    table: Table,
    results: &MatchResults,
    indices: Option<&[usize]>,
) -> Result<(Workbook, usize), XlsxError> {
    let mut book = Workbook::new();
    let sheet = book.add_worksheet();
    let headers = table.headers();
    let title = match table {
        Table::Hits => "Matched Hits",
        Table::Missed => "Missed Alleles",
        Table::Coverage => "Locus Coverage",
    };
    sheet.set_name(title)?;
    let header = Format::new()
        .set_bold()
        .set_font_color(0xFFFFFF)
        .set_background_color(0x205072);
    sheet.write_row_with_format(0, 0, headers.iter().copied(), &header)?;
    sheet.set_freeze_panes(1, 0)?;
    for (col, &name) in headers.iter().enumerate() {
        let width = match name {
            "FwdTemplate" | "RevTemplate" => 36,
            "Allele" => 30,
            "Reason" => 50,
            _ => 20,
        };
        sheet.set_column_width(col as u16, width)?;
    }
    let mut row = 0u32;
    match table {
        Table::Hits => {
            let templates = Templates::new(results);
            let mono = Format::new().set_font_name("Consolas");
            for h in rows(&results.hits, indices) {
                row += 1;
                sheet.write_row(row, 0, [&h.allele, &h.accession, &h.locus])?;
                sheet.write_row(
                    row,
                    3,
                    [
                        h.start,
                        h.end,
                        h.length,
                        h.fwd_mismatches,
                        h.rev_mismatches,
                        h.fwd_mismatches + h.rev_mismatches,
                    ]
                    .map(|n| n as f64),
                )?;
                sheet.write_row_with_format(row, 9, templates.marked(h), &mono)?;
            }
        }
        Table::Missed => {
            for m in rows(&results.missed, indices) {
                row += 1;
                sheet.write_row(
                    row,
                    0,
                    [&m.allele, &m.accession, &m.locus, &m.reason.label()],
                )?;
                sheet.write_row(row, 4, [m.fwd_hits as f64, m.rev_hits as f64])?;
            }
        }
        Table::Coverage => {
            let pct = Format::new().set_num_format("0.00");
            for c in rows(&results.locus_coverage, indices) {
                row += 1;
                sheet.write_string(row, 0, &c.locus)?;
                sheet.write_row(
                    row,
                    1,
                    [
                        c.matched_alleles as f64,
                        c.missed_alleles as f64,
                        c.total_alleles as f64,
                    ],
                )?;
                sheet.write_number_with_format(row, 4, c.coverage_pct, &pct)?;
            }
        }
    }
    if row > 0 {
        sheet.autofilter(0, 0, row, headers.len() as u16 - 1)?;
    }
    Ok((book, row as usize))
}

pub fn export_xlsx(
    path: &Path,
    table: Table,
    results: &MatchResults,
    indices: Option<&[usize]>,
) -> Result<usize, String> {
    let (mut book, count) = workbook(table, results, indices).map_err(|e| e.to_string())?;
    book.save(path)
        .map_err(|e| format!("Failed to save {}: {e}", path.display()))?;
    Ok(count)
}

fn rows<'a, T>(
    items: &'a [T],
    indices: Option<&'a [usize]>,
) -> impl ExactSizeIterator<Item = &'a T> {
    (0..indices.map_or(items.len(), <[usize]>::len))
        .map(move |i| &items[indices.map_or(i, |ids| ids[i])])
}

fn escape_field(value: &str, sep: char) -> String {
    if value.contains(sep) || value.contains('"') || value.contains('\n') || value.contains('\r') {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_string()
    }
}

fn write_hits_delimited<W: Write>(
    w: &mut W,
    results: &MatchResults,
    indices: Option<&[usize]>,
    sep: char,
) -> Result<usize, String> {
    writeln!(w, "{}", Table::Hits.headers().join(&sep.to_string()))
        .map_err(|e| format!("Write error: {e}"))?;
    let templates = Templates::new(results);
    for h in rows(&results.hits, indices) {
        let [forward, reverse] = templates.marked(h);
        writeln!(
            w,
            "{}{s}{}{s}{}{s}{}{s}{}{s}{}{s}{}{s}{}{s}{}{s}{}{s}{}",
            escape_field(&h.allele, sep),
            escape_field(&h.accession, sep),
            escape_field(&h.locus, sep),
            h.start,
            h.end,
            h.length,
            h.fwd_mismatches,
            h.rev_mismatches,
            h.fwd_mismatches + h.rev_mismatches,
            forward,
            reverse,
            s = sep
        )
        .map_err(|e| format!("Write error: {e}"))?;
    }

    w.flush().map_err(|e| format!("Flush error: {e}"))?;
    Ok(rows(&results.hits, indices).len())
}

pub fn export_hits_delimited(
    path: &Path,
    results: &MatchResults,
    indices: Option<&[usize]>,
    sep: char,
) -> Result<usize, String> {
    let file =
        File::create(path).map_err(|e| format!("Failed to create {}: {e}", path.display()))?;
    let mut w = BufWriter::new(file);
    write_hits_delimited(&mut w, results, indices, sep)
}

fn write_missed_csv<W: Write>(
    w: &mut W,
    results: &MatchResults,
    indices: Option<&[usize]>,
) -> Result<usize, String> {
    writeln!(w, "{}", Table::Missed.headers().join(","))
        .map_err(|e| format!("Write error: {e}"))?;

    for m in rows(&results.missed, indices) {
        writeln!(
            w,
            "{},{},{},{},{},{}",
            escape_field(&m.allele, ','),
            escape_field(&m.accession, ','),
            escape_field(&m.locus, ','),
            escape_field(&m.reason.label(), ','),
            m.fwd_hits,
            m.rev_hits,
        )
        .map_err(|e| format!("Write error: {e}"))?;
    }

    w.flush().map_err(|e| format!("Flush error: {e}"))?;
    Ok(rows(&results.missed, indices).len())
}

pub fn export_missed_csv(
    path: &Path,
    results: &MatchResults,
    indices: Option<&[usize]>,
) -> Result<usize, String> {
    let file =
        File::create(path).map_err(|e| format!("Failed to create {}: {e}", path.display()))?;
    let mut w = BufWriter::new(file);
    write_missed_csv(&mut w, results, indices)
}

fn write_coverage_csv<W: Write>(
    w: &mut W,
    results: &MatchResults,
    indices: Option<&[usize]>,
) -> Result<usize, String> {
    writeln!(w, "{}", Table::Coverage.headers().join(","))
        .map_err(|e| format!("Write error: {e}"))?;

    for c in rows(&results.locus_coverage, indices) {
        writeln!(
            w,
            "{},{},{},{},{:.2}",
            escape_field(&c.locus, ','),
            c.matched_alleles,
            c.missed_alleles,
            c.total_alleles,
            c.coverage_pct,
        )
        .map_err(|e| format!("Write error: {e}"))?;
    }

    w.flush().map_err(|e| format!("Flush error: {e}"))?;
    Ok(rows(&results.locus_coverage, indices).len())
}

pub fn export_coverage_csv(
    path: &Path,
    results: &MatchResults,
    indices: Option<&[usize]>,
) -> Result<usize, String> {
    let file =
        File::create(path).map_err(|e| format!("Failed to create {}: {e}", path.display()))?;
    let mut w = BufWriter::new(file);
    write_coverage_csv(&mut w, results, indices)
}

fn write_amplicons_fasta<W: Write>(
    w: &mut W,
    results: &MatchResults,
    indices: Option<&[usize]>,
) -> Result<usize, String> {
    let mut count = 0usize;
    for h in rows(&results.hits, indices) {
        if let Some(rec) = results.db.records.get(h.allele_index)
            && h.end <= rec.sequence.len()
            && h.start < h.end
        {
            let amplicon = &rec.sequence[h.start..h.end];
            if h.accession.is_empty() {
                writeln!(
                    w,
                    ">{} start={} end={} len={} fwd_mm={} rev_mm={}",
                    h.allele, h.start, h.end, h.length, h.fwd_mismatches, h.rev_mismatches
                )
                .map_err(|e| format!("Write error: {e}"))?;
            } else {
                writeln!(
                    w,
                    ">{} {} start={} end={} len={} fwd_mm={} rev_mm={}",
                    h.allele,
                    h.accession,
                    h.start,
                    h.end,
                    h.length,
                    h.fwd_mismatches,
                    h.rev_mismatches
                )
                .map_err(|e| format!("Write error: {e}"))?;
            }

            for chunk in amplicon.chunks(80) {
                w.write_all(chunk)
                    .map_err(|e| format!("Write error: {e}"))?;
                writeln!(w).map_err(|e| format!("Write error: {e}"))?;
            }
            count += 1;
        }
    }

    w.flush().map_err(|e| format!("Flush error: {e}"))?;
    Ok(count)
}

pub fn export_amplicons_fasta(
    path: &Path,
    results: &MatchResults,
    indices: Option<&[usize]>,
) -> Result<usize, String> {
    let file =
        File::create(path).map_err(|e| format!("Failed to create {}: {e}", path.display()))?;
    let mut w = BufWriter::new(file);
    write_amplicons_fasta(&mut w, results, indices)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufReader, Cursor};
    use std::sync::Arc;

    use crate::fasta::AlleleDatabase;
    use crate::matcher::{MatchParams, run_match};

    fn sample_results() -> MatchResults {
        let fasta = "\
>HLA:HLA00001 A*01:01 30 bp
ATGGCCGTCACCCCCCCCCCCTGGTCCCAA
>CustomSeq
ATGGCCGTCACCCCCCCCCCCTGGTCCCAA
>HLA:HLA00002 A*01:02 30 bp
TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT
";
        let db = Arc::new(
            AlleleDatabase::parse_reader(
                BufReader::new(Cursor::new(fasta.as_bytes())),
                "test".to_string(),
            )
            .unwrap(),
        );
        let params = MatchParams {
            query: String::new(),
            primer_fwd: "ATGGCCGTCA".to_string(),
            primer_rvs: "TTGGGACCAG".to_string(), // RC = CTGGTCCCAA
            end_identity: 3,
            max_mismatch: 0,
            flip_reverse: true,
            product_size_min: -1,
            product_size_max: -1,
        };
        run_match(db, &params).unwrap()
    }

    fn mixed_case_results() -> MatchResults {
        let mut res = sample_results();
        let hit = &mut res.hits[1];
        hit.fwd_template.replace_range(..1, "C");
        hit.rev_template.replace_range(9.., "T");
        hit.fwd_mismatches = 1;
        hit.rev_mismatches = 1;
        res
    }

    #[test]
    fn mismatch_case_uses_recorded_motifs() {
        let mut res = mixed_case_results();
        res.params.primer_fwd.clear();
        res.params.primer_rvs.clear();
        for sep in [',', '\t'] {
            let mut out = Vec::new();
            write_hits_delimited(&mut out, &res, Some(&[1]), sep).unwrap();
            let text = String::from_utf8(out).unwrap();
            assert!(
                text.lines()
                    .nth(1)
                    .unwrap()
                    .ends_with(&format!("cTGGCCGTCA{sep}CTGGTCCCAt"))
            );
        }
        assert_eq!(mark_mismatches("AGCT", &encode_primer("RRRR")), "AGct");
        assert_eq!(res.hits[1].fwd_template, "CTGGCCGTCA");
    }

    #[test]
    fn workbooks_keep_scoped_rows_and_types() {
        use std::io::Read;
        let res = mixed_case_results();
        for (table, indices, expected, value) in [
            (Table::Hits, &[1][..], "cTGGCCGTCA", "2"),
            (Table::Coverage, &[1][..], "CustomSeq", "100"),
            (Table::Missed, &[0][..], "Neither primer bound", "0"),
        ] {
            let (mut book, n) = workbook(table, &res, Some(indices)).unwrap();
            assert_eq!(n, 1);
            let bytes = book.save_to_buffer().unwrap();
            let mut zip = zip::ZipArchive::new(Cursor::new(bytes)).unwrap();
            let mut strings = String::new();
            zip.by_name("xl/sharedStrings.xml")
                .unwrap()
                .read_to_string(&mut strings)
                .unwrap();
            assert!(strings.contains(expected));
            if matches!(table, Table::Hits) {
                assert!(strings.contains("CTGGTCCCAt"));
                assert!(!strings.contains("A*01:01"));
            }
            let mut sheet = String::new();
            zip.by_name("xl/worksheets/sheet1.xml")
                .unwrap()
                .read_to_string(&mut sheet)
                .unwrap();
            assert!(sheet.contains(&format!("<v>{value}</v>")));
            assert!(sheet.contains("<autoFilter"));
            assert!(sheet.contains("state=\"frozen\""));
            assert_eq!(sheet.matches("<row ").count(), 2);
        }
        assert_eq!(workbook(Table::Hits, &res, Some(&[])).unwrap().1, 0);
    }

    #[test]
    fn test_escape_field() {
        assert_eq!(escape_field("plain", ','), "plain");
        assert_eq!(escape_field("a,b", ','), "\"a,b\"");
        assert_eq!(escape_field("a\"b", ','), "\"a\"\"b\"");
        assert_eq!(escape_field("a,b", '\t'), "a,b");
        assert_eq!(escape_field("a\tb", '\t'), "\"a\tb\"");
    }

    #[test]
    fn scoped_exports() {
        let res = sample_results();
        let mut out = Vec::new();
        assert_eq!(
            write_hits_delimited(&mut out, &res, Some(&[1]), ',').unwrap(),
            1
        );
        assert!(
            String::from_utf8(out)
                .unwrap()
                .lines()
                .nth(1)
                .unwrap()
                .starts_with("CustomSeq,")
        );
        assert_eq!(
            write_amplicons_fasta(&mut Vec::new(), &res, Some(&[0])).unwrap(),
            1
        );
        assert_eq!(
            write_missed_csv(&mut Vec::new(), &res, Some(&[])).unwrap(),
            0
        );
        let mut out = Vec::new();
        assert_eq!(
            write_coverage_csv(&mut out, &res, Some(&[1, 0])).unwrap(),
            2
        );
        assert!(
            String::from_utf8(out)
                .unwrap()
                .lines()
                .nth(1)
                .unwrap()
                .starts_with("CustomSeq,")
        );
    }

    #[test]
    fn test_export_formats() {
        let res = sample_results();

        let mut csv_buf = Vec::new();
        let hit_cnt = write_hits_delimited(&mut csv_buf, &res, None, ',').unwrap();
        assert_eq!(hit_cnt, 2);
        let csv = String::from_utf8(csv_buf).unwrap();
        assert!(csv.starts_with("Allele,Accession,Locus,Start,End,Length,"));
        assert!(csv.contains("A*01:01,HLA:HLA00001,A,0,30,30,0,0,0,ATGGCCGTCA,CTGGTCCCAA"));

        let mut miss_buf = Vec::new();
        let miss_cnt = write_missed_csv(&mut miss_buf, &res, None).unwrap();
        assert_eq!(miss_cnt, 1);
        let miss = String::from_utf8(miss_buf).unwrap();
        assert!(miss.contains("A*01:02,HLA:HLA00002,A,Neither primer bound,0,0"));

        let mut cov_buf = Vec::new();
        let cov_cnt = write_coverage_csv(&mut cov_buf, &res, None).unwrap();
        assert_eq!(cov_cnt, 2);
        let cov = String::from_utf8(cov_buf).unwrap();
        assert!(cov.contains("A,1,1,2,50.00"));
        assert!(cov.contains("CustomSeq,1,0,1,100.00"));

        let mut fa_buf = Vec::new();
        let fa_cnt = write_amplicons_fasta(&mut fa_buf, &res, None).unwrap();
        assert_eq!(fa_cnt, 2);
        let fa = String::from_utf8(fa_buf).unwrap();
        assert!(fa.contains(">A*01:01 HLA:HLA00001 start=0 end=30 len=30 fwd_mm=0 rev_mm=0\n"));
        // Empty accession must not introduce a double space
        assert!(fa.contains(">CustomSeq start=0 end=30 len=30 fwd_mm=0 rev_mm=0\n"));
    }
}
