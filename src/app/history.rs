use super::{ActiveTab, BgEvent, DataSourceMode, HlaPrimerApp, MatchParams, MatchResults, egui};
use bincode::Options;
use flate2::{Compression, read::GzDecoder, write::GzEncoder};
use std::{
    fs::{self, File},
    io::{self, BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
    sync::Arc,
    thread,
    time::{SystemTime, UNIX_EPOCH},
};

#[derive(serde::Serialize, serde::Deserialize, Clone)]
struct Summary {
    name: String,
    source: String,
    params: Box<MatchParams>,
    matched: usize,
    total: usize,
    hits: usize,
    missed: usize,
    truncated: bool,
    loci: Vec<(String, usize, usize)>,
}

impl Summary {
    fn new(name: String, r: &MatchResults) -> Self {
        Self {
            name,
            source: r.db.source_label.clone(),
            params: r.params.clone(),
            matched: r.matched_unique_alleles,
            total: r.total_searched,
            hits: r.hits.len(),
            missed: r.missed.len(),
            truncated: r.truncated_hits,
            loci: r
                .locus_coverage
                .iter()
                .map(|c| (c.locus.clone(), c.matched_alleles, c.total_alleles))
                .collect(),
        }
    }

    fn details(&self) -> Vec<String> {
        let p = &self.params;
        vec![
            self.name.clone(),
            self.source.clone(),
            format!("{} / {}", self.matched, self.total),
            format!(
                "{}{}",
                self.hits,
                if self.truncated { " (truncated)" } else { "" }
            ),
            self.missed.to_string(),
            if p.query.is_empty() {
                "All".into()
            } else {
                p.query.clone()
            },
            p.primer_fwd.clone(),
            p.primer_rvs.clone(),
            p.end_identity.to_string(),
            p.max_mismatch.to_string(),
            p.flip_reverse.to_string(),
            format!("{} to {}", p.product_size_min, p.product_size_max),
        ]
    }
}

fn directory() -> PathBuf {
    crate::download::cache_dir().join("runs-v1")
}

fn invalid(e: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, e.to_string())
}

fn save(path: &Path, name: String, r: &MatchResults) -> io::Result<()> {
    let temp = path.with_extension("tmp");
    let file = File::create_new(&temp)?;
    let result = (|| {
        let mut out = BufWriter::new(file);
        bincode::options()
            .with_limit(16 << 20)
            .serialize_into(&mut out, &Summary::new(name, r))
            .map_err(invalid)?;
        let mut zipped = GzEncoder::new(out, Compression::fast());
        bincode::options()
            .serialize_into(&mut zipped, r)
            .map_err(invalid)?;
        zipped.finish()?.flush()?;
        fs::rename(&temp, path)
    })();
    if result.is_err() {
        let _ = fs::remove_file(temp);
    }
    result
}

fn header(reader: &mut impl Read) -> io::Result<Summary> {
    bincode::options()
        .with_limit(16 << 20)
        .deserialize_from(reader)
        .map_err(invalid)
}

fn load(path: &Path) -> io::Result<MatchResults> {
    let mut input = BufReader::new(File::open(path)?);
    header(&mut input)?;
    let mut zipped = GzDecoder::new(input);
    let r: MatchResults = bincode::options()
        .with_limit(8_u64 << 30)
        .deserialize_from(&mut zipped)
        .map_err(invalid)?;
    // Read through the gzip trailer to verify the checksum before displaying the run.
    if zipped.read(&mut [0])? != 0
        || r.hits.iter().any(|h| {
            r.db.records
                .get(h.allele_index)
                .is_none_or(|a| h.start >= h.end || h.end > a.sequence.len())
        })
    {
        return Err(invalid("Invalid saved run"));
    }
    Ok(r)
}

#[derive(Default)]
pub(super) struct History {
    open: bool,
    name: String,
    entries: Vec<(PathBuf, Summary)>,
    selected: Vec<usize>,
    removing: Option<usize>,
    error: Option<String>,
    pub busy: bool,
}

impl History {
    fn refresh(&mut self) {
        self.selected.clear();
        self.removing = None;
        self.entries.clear();
        self.error = None;
        let dir = directory();
        if !dir.exists() {
            return;
        }
        let files = match fs::read_dir(dir) {
            Ok(files) => files,
            Err(e) => {
                self.error = Some(e.to_string());
                return;
            }
        };
        for file in files.flatten() {
            let path = file.path();
            if path.extension().is_none_or(|ext| ext != "run") {
                continue;
            }
            match File::open(&path).and_then(|mut f| header(&mut f)) {
                Ok(info) => self.entries.push((path, info)),
                Err(e) => self.error = Some(format!("Could not read {} • {e}", path.display())),
            }
        }
        self.entries.sort_by(|a, b| b.0.cmp(&a.0));
    }

    fn compare(&self, ui: &mut egui::Ui) {
        let [a, b] = self.selected.as_slice() else {
            return;
        };
        let (a, b) = (&self.entries[*a].1, &self.entries[*b].1);
        let mut row = |title: &str, left: String, right: String| {
            ui.columns(3, |cols| {
                cols[0].label(title);
                if left != right {
                    cols[1].strong(left);
                    cols[2].strong(right);
                } else {
                    cols[1].label(left);
                    cols[2].label(right);
                }
            });
        };
        let labels = [
            "Run",
            "Database",
            "Matched / searched",
            "Amplicons",
            "Missed",
            "Query",
            "Forward",
            "Reverse",
            "End identity",
            "Max mismatches",
            "Flip reverse",
            "Size (-1 unbounded)",
        ];
        for ((key, left), right) in labels.iter().zip(a.details()).zip(b.details()) {
            row(key, left, right);
        }
        let mut loci = std::collections::BTreeMap::new();
        for (index, run) in [a, b].iter().enumerate() {
            for (name, m, t) in &run.loci {
                loci.entry(name)
                    .or_insert_with(|| ["—".to_string(), "—".to_string()])[index] =
                    format!("{m} / {t}");
            }
        }
        for (locus, [left, right]) in loci {
            row(locus, left, right);
        }
    }
}

impl HlaPrimerApp {
    pub(super) fn history_button(&mut self, ui: &mut egui::Ui) {
        if ui.button("Run history").clicked() {
            self.history.refresh();
            self.history.open = true;
        }
    }
    pub(super) fn history_window(&mut self, ctx: &egui::Context) {
        let busy = self.is_busy();
        let h = &mut self.history;
        if !h.open {
            return;
        }
        let mut open = true;
        let mut remove = None;
        let window = egui::Window::new("Run history")
            .open(&mut open)
            .default_size([660., 480.])
            .vscroll(true);
        window.show(ctx, |ui| {
            ui.label("Saved runs include the entire database and results, stored locally without encryption.");
            ui.small(directory().display().to_string());
            if let Some(e) = &h.error {
                ui.colored_label(ui.visuals().error_fg_color, e);
            }
            if h.busy {
                ui.spinner();
            }
            ui.add_enabled_ui(!busy, |ui| {
                if let Some(r) = &self.results {
                    ui.horizontal_wrapped(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut h.name).hint_text("Run name").char_limit(100));
                        if ui.add_enabled(!h.name.trim().is_empty(), egui::Button::new("Save displayed results")).clicked() {
                            let name = h.name.trim().to_owned();
                            let results = Arc::clone(r);
                            let tx = self.bg_tx.clone();
                            let ctx = ctx.clone();
                            h.busy = true;
                            thread::spawn(move || {
                                let dir = directory();
                                let id = SystemTime::now().duration_since(UNIX_EPOCH).unwrap_or_default().as_nanos();
                                let result = fs::create_dir_all(&dir).and_then(|_| save(&dir.join(format!("{id}.run")), name, &results));
                                let _ = tx.send(BgEvent::Saved(result));
                                ctx.request_repaint();
                            });
                        }
                    });
                }
                ui.separator();
                if h.entries.is_empty() {
                    ui.label("No saved runs yet.");
                } else {
                    ui.label("Check two runs to compare. Differences appear in bold.");
                }
                let list = egui::ScrollArea::vertical().id_salt("run_list").max_height(160.);
                list.show(ui, |ui| {
                    for (i, (path, info)) in h.entries.iter().enumerate() {
                        ui.horizontal_wrapped(|ui| {
                            let mut checked = h.selected.contains(&i);
                            if ui
                                .add_enabled(checked || h.selected.len() < 2, egui::Checkbox::new(&mut checked, &info.name))
                                .changed()
                            {
                                if checked {
                                    h.selected.push(i);
                                } else {
                                    h.selected.retain(|v| *v != i);
                                }
                            }
                            if ui.button("Reopen").clicked() {
                                h.busy = true;
                                let tx = self.bg_tx.clone();
                                let path = path.clone();
                                let ctx = ctx.clone();
                                thread::spawn(move || {
                                    let _ = tx.send(BgEvent::MatchFinished {
                                        res: load(&path).map(Arc::new).map_err(|e| e.to_string()),
                                        reopened: true,
                                    });
                                    ctx.request_repaint();
                                });
                            }
                            if h.removing == Some(i) {
                                if ui.button("Confirm delete").clicked() {
                                    remove = Some(path.clone());
                                }
                                if ui.button("Cancel").clicked() {
                                    h.removing = None;
                                }
                            } else if ui.small_button("Delete").clicked() {
                                h.removing = Some(i);
                            }
                            ui.small(format!("{} • {} / {}", info.source, info.matched, info.total));
                        });
                    }
                });
                h.compare(ui);
            });
        });
        h.open = open;
        if let Some(path) = remove {
            match fs::remove_file(path) {
                Ok(()) => h.refresh(),
                Err(e) => h.error = Some(e.to_string()),
            }
        }
    }

    pub(super) fn saved(&mut self, result: io::Result<()>) {
        self.history.busy = false;
        match result {
            Ok(()) => {
                self.history.name.clear();
                self.history.refresh();
                self.status_msg = Some("Run saved".into());
            }
            Err(e) => self.history.error = Some(e.to_string()),
        }
    }

    pub(super) fn reopened(&mut self, result: &Result<Arc<MatchResults>, String>) {
        self.history.busy = false;
        let r = match result {
            Ok(r) => r,
            Err(e) => {
                self.history.error = Some(e.to_string());
                return;
            }
        };
        self.history.open = false;
        let p = &r.params;
        self.query = p.query.clone();
        self.primer_fwd = p.primer_fwd.clone();
        self.primer_rvs = p.primer_rvs.clone();
        self.end_identity = p.end_identity;
        self.max_mismatch = p.max_mismatch;
        self.flip_reverse = p.flip_reverse;
        self.product_size_min = p.product_size_min;
        self.product_size_max = p.product_size_max;
        self.source_mode = DataSourceMode::CustomFasta;
        self.custom_db = Some(r.db.clone());
        self.filter_text.clear();
        self.active_tab = ActiveTab::Matches;
        self.error_msg = None;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn snapshot_round_trip_and_truncation() {
        let db = crate::fasta::AlleleDatabase::parse_reader(
            BufReader::new(&b">sample\nACGTACGTACGT\n"[..]),
            "test release".into(),
        )
        .unwrap();
        let p = MatchParams {
            primer_fwd: "ACGT".into(),
            primer_rvs: "ACGT".into(),
            max_mismatch: 0,
            ..Default::default()
        };
        let r = crate::matcher::run_match(Arc::new(db), &p).unwrap();
        let path = std::env::temp_dir().join(format!("test-run-{}.run", std::process::id()));
        save(&path, "Test run".into(), &r).unwrap();
        let summary = header(&mut File::open(&path).unwrap()).unwrap();
        assert_eq!(summary.name, "Test run");
        assert_eq!(summary.source, "test release");
        let restored = load(&path).unwrap();
        assert_eq!(restored.params.primer_fwd, p.primer_fwd);
        assert_eq!(restored.db.records[0].sequence, r.db.records[0].sequence);
        assert_eq!(restored.hits.len(), r.hits.len());
        assert!(!restored.hits.is_empty());
        let file = File::options().write(true).open(&path).unwrap();
        file.set_len(file.metadata().unwrap().len() - 3).unwrap();
        assert!(load(&path).is_err());
        fs::remove_file(path).unwrap();
    }
}
