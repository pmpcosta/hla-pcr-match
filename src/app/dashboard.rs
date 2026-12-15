use super::{ActiveTab, HlaPrimerApp, egui};
use crate::matcher::{MatchResults, MissReason};
use std::collections::BTreeMap;

fn category(reason: &MissReason) -> &'static str {
    match reason {
        MissReason::NeitherPrimerBound => "Neither primer bound",
        MissReason::ForwardNotBound => "Forward primer did not bind",
        MissReason::ReverseNotBound => "Reverse primer did not bind",
        MissReason::InvalidOrientation => "Invalid orientation",
        MissReason::ProductSizeOutOfRange { .. } => "Product size out of range",
    }
}

pub(super) enum Filter {
    Locus(String),
    Reason(&'static str),
}

impl Filter {
    pub(super) fn includes(&self, locus: &str, reason: Option<&MissReason>) -> bool {
        match self {
            Self::Locus(name) => name == locus,
            Self::Reason(label) => reason.is_none_or(|r| category(r) == *label),
        }
    }
}

#[derive(Default)]
pub(super) struct Dashboard {
    pub open: bool,
    pub filter: Option<Filter>,
    counts: BTreeMap<&'static str, usize>,
}

impl Dashboard {
    pub fn reset(&mut self, results: &MatchResults) {
        self.filter = None;
        self.counts.clear();
        for miss in &results.missed {
            *self.counts.entry(category(&miss.reason)).or_default() += 1;
        }
    }
}

fn bar(ui: &mut egui::Ui, label: String, ratio: f32) -> bool {
    let (rect, response) =
        ui.allocate_exact_size(egui::vec2(ui.available_width(), 26.), egui::Sense::click());
    let style = ui.style().interact(&response);
    ui.painter().rect_filled(rect, 4., style.weak_bg_fill);
    let mut filled = rect;
    filled.set_width(rect.width() * ratio);
    ui.painter().rect_filled(
        filled,
        4.,
        ui.visuals().selection.bg_fill.gamma_multiply(0.55),
    );
    ui.painter()
        .with_clip_rect(rect.intersect(ui.clip_rect()))
        .text(
            rect.left_center() + egui::vec2(6., 0.),
            egui::Align2::LEFT_CENTER,
            &label,
            egui::TextStyle::Body.resolve(ui.style()),
            style.text_color(),
        );
    response
        .on_hover_cursor(egui::CursorIcon::PointingHand)
        .on_hover_text(label)
        .clicked()
}

impl HlaPrimerApp {
    pub(super) fn dashboard_ui(&mut self, ui: &mut egui::Ui) {
        let Some(res) = &self.results else { return };
        let mut choice = None;
        ui.horizontal_wrapped(|ui| {
            if ui.button("Results dashboard").clicked() {
                self.dashboard.open = true;
            }
            if let Some(filter) = &self.dashboard.filter {
                ui.label(match filter {
                    Filter::Locus(l) => format!("Locus = {l}"),
                    Filter::Reason(r) => format!("Miss reason = {r} (Missed Alleles only)"),
                });
                if ui.small_button("Clear chart filter").clicked() {
                    self.dashboard.filter = None;
                    self.indices_dirty = true;
                }
            }
        });
        egui::Window::new("Results dashboard")
            .open(&mut self.dashboard.open)
            .default_width(430.)
            .default_height(400.)
            .vscroll(true)
            .show(ui.ctx(), |ui| {
                ui.label("Full run • Select a bar to replace current filters and open the table.");
                ui.heading("Missed alleles by reason");
                if res.missed.is_empty() {
                    ui.label("No missed alleles.");
                }
                for (&label, &n) in &self.dashboard.counts {
                    let fraction = n as f32 / res.missed.len() as f32;
                    if bar(
                        ui,
                        format!("{label}  ·  {n} ({:.1}%)", fraction * 100.),
                        fraction,
                    ) {
                        choice = Some((Filter::Reason(label), ActiveTab::Missed));
                    }
                }
                ui.add_space(10.);
                ui.heading("Coverage by locus");
                if res.locus_coverage.is_empty() {
                    ui.label("No loci to display.");
                }
                for c in &res.locus_coverage {
                    if bar(
                        ui,
                        format!(
                            "{}  ·  {}/{} ({:.1}%)",
                            c.locus, c.matched_alleles, c.total_alleles, c.coverage_pct
                        ),
                        c.coverage_pct as f32 / 100.,
                    ) {
                        choice = Some((
                            Filter::Locus(c.locus.clone()),
                            if c.matched_alleles == 0 {
                                ActiveTab::Missed
                            } else {
                                ActiveTab::Matches
                            },
                        ));
                    }
                }
            });
        if let Some((filter, tab)) = choice {
            self.dashboard.open = false;
            self.dashboard.filter = Some(filter);
            self.active_tab = tab;
            self.filter_text.clear();
            self.selected_hit_idx = None;
            self.indices_dirty = true;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_loci_and_grouped_size_ranges() {
        let a = Filter::Locus("A".into());
        assert!(a.includes("A", None));
        assert!(!a.includes("MICA", None));
        let size = |n| MissReason::ProductSizeOutOfRange {
            min_found: n,
            max_found: n,
        };
        let filter = Filter::Reason(category(&size(5)));
        assert!(filter.includes("A", Some(&size(9))));
        assert!(!filter.includes("A", Some(&MissReason::InvalidOrientation)));
    }
}
