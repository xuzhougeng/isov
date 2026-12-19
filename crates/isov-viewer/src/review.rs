//! Molecule colors are local to the selected review mode, independent of cell fills.
use eframe::egui::{self, Color32, RichText};
use isov_core::{lang::tr, transcripts::TranscriptTile};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Review {
    pub column: usize,
    pub other: Option<usize>,
    pub shared_ids: bool,
}

const MISSING: u32 = 0;
const UNASSIGNED: u32 = 1;
const BOTH: u32 = 2;
const FIRST: u32 = 3;
const SECOND: u32 = 4;
const CHANGED: u32 = 5;

pub fn assignment(name: &str) -> bool {
    name.eq_ignore_ascii_case("cell_id") || name.to_ascii_lowercase().starts_with("assignment_")
}

fn compare(a: &str, b: &str, shared: bool) -> u32 {
    if a.is_empty() || b.is_empty() {
        return MISSING;
    }
    match (a.eq_ignore_ascii_case("UNASSIGNED"), b.eq_ignore_ascii_case("UNASSIGNED")) {
        (true, true) => UNASSIGNED,
        (false, true) => FIRST,
        (true, false) => SECOND,
        (false, false) if shared && a != b => CHANGED,
        (false, false) => BOTH,
    }
}

impl Review {
    pub fn resolve(names: &[String], name: &str, other: Option<&str>, shared_ids: bool) -> Option<Self> {
        let index = |s: &str| names.iter().position(|n| n.eq_ignore_ascii_case(s)).filter(|&i| i != 0);
        let column = index(name)?;
        let other = match other {
            Some(b) if assignment(name) && assignment(b) => index(b).filter(|&i| i != column)?,
            Some(_) => return None,
            None => return Some(Self { column, other: None, shared_ids: false }),
        };
        Some(Self { column, other: Some(other), shared_ids })
    }

    pub fn slot(self, tile: &TranscriptTile, row: usize, name: &str) -> u32 {
        let value = tile.field(row, self.column);
        if let Some(other) = self.other {
            return compare(value, tile.field(row, other), self.shared_ids);
        }
        if value.is_empty() {
            return MISSING;
        }
        if value.eq_ignore_ascii_case("UNASSIGNED") && assignment(name) {
            return UNASSIGNED;
        }
        if name.eq_ignore_ascii_case("overlaps_nucleus") {
            return match value {
                "1" | "true" => BOTH,
                "0" | "false" => CHANGED,
                _ => MISSING,
            };
        }
        if name.eq_ignore_ascii_case("qv") {
            return value
                .parse::<f32>()
                .ok()
                .filter(|v| v.is_finite())
                .map_or(MISSING, |q| 6 + ((q - 20.0).clamp(0.0, 20.0) * 12.45).round() as u32);
        }
        // Stable across tiles and sessions. IDs may collide in the palette, so always
        // show the original text on hover and compare the actual values above.
        let hash = value.bytes().fold(2166136261u32, |h, c| (h ^ c as u32).wrapping_mul(16777619));
        6 + hash % 250
    }
}

pub fn palette(qv: bool) -> [[u8; 4]; 256] {
    std::array::from_fn(|i| {
        let [r, g, b] = match i {
            0 => [142, 147, 164],
            1 => [240, 241, 250],
            2 => [67, 210, 167],
            3 => [255, 178, 55],
            4 => [69, 173, 255],
            5 => [255, 72, 128],
            _ if qv => {
                let t = (i - 6) as f32 / 249.0;
                [65 + (190.0 * t) as u8, 130 + (105.0 * t) as u8, 245 - (174.0 * t) as u8]
            }
            _ => egui::ecolor::Hsva::new(i as f32 * 0.618034 % 1.0, 0.68, 1.0, 1.0).to_srgb(),
        };
        [r, g, b, 255]
    })
}

fn select(
    ui: &mut egui::Ui,
    id: &str,
    names: &[String],
    old: Option<usize>,
    allowed: impl Fn(usize) -> bool,
) -> Option<usize> {
    let mut new = old;
    let off = tr("关闭", "Off");
    egui::ComboBox::from_id_salt(id)
        .width(ui.available_width())
        .truncate()
        .selected_text(old.map_or(off, |i| &names[i]))
        .show_ui(ui, |ui| {
            ui.selectable_value(&mut new, None, off);
            for (i, name) in names.iter().enumerate().skip(1).filter(|&(i, _)| allowed(i)) {
                ui.selectable_value(&mut new, Some(i), name);
            }
        });
    new
}

pub fn panel(ui: &mut egui::Ui, names: &[String], review: &mut Option<Review>) {
    ui.label(RichText::new(tr("转录本着色", "Transcript coloring")).strong());
    let old = review.map(|r| r.column);
    let selected = select(ui, "molecule", names, old, |_| true);
    if selected != old {
        *review = selected.map(|column| Review { column, other: None, shared_ids: false });
    }
    let Some(r) = review else { return };
    let name = &names[r.column];
    let allowed = |i: usize| i != r.column && assignment(&names[i]);
    if assignment(name) && (1..names.len()).any(allowed) {
        ui.label(tr("对比分配结果", "Compare assignments"));
        let other = select(ui, "compare", names, r.other, allowed);
        if r.other != other {
            r.shared_ids = false;
            r.other = other;
        }
    }
    let colors = palette(name.eq_ignore_ascii_case("qv"));
    let key = |ui: &mut egui::Ui, slot: u32, text: &str| {
        let [r, g, b, _] = colors[slot as usize];
        let galley = ui.painter().layout_no_wrap(
            text.to_owned(),
            egui::TextStyle::Body.resolve(ui.style()),
            ui.visuals().text_color(),
        );
        let (rect, _) = ui.allocate_exact_size(egui::vec2(galley.size().x + 17.0, galley.size().y), egui::Sense::hover());
        ui.painter().circle(rect.left_center() + egui::vec2(6., 0.), 5.0, Color32::from_rgb(r, g, b), (0.6, Color32::GRAY));
        ui.painter().galley(rect.min + egui::vec2(17., 0.), galley, ui.visuals().text_color());
    };
    if r.other.is_some() {
        ui.checkbox(&mut r.shared_ids, tr("两列使用同一套细胞 ID", "Shared cell IDs"))
            .on_hover_text(tr("仅在两套编号已对应时比较 ID", "Only enable for matched cell identifiers"));
        ui.horizontal_wrapped(|ui| {
            key(ui, BOTH, if r.shared_ids { tr("同一细胞", "Same ID") } else { tr("都分配", "Both") });
            if r.shared_ids {
                key(ui, CHANGED, tr("不同细胞", "Different ID"));
            }
            key(ui, FIRST, tr("仅第一列", "First only"));
            key(ui, SECOND, tr("仅第二列", "Second only"));
            key(ui, UNASSIGNED, tr("都未分配", "Neither"));
            key(ui, MISSING, tr("缺失", "Missing"));
        });
    } else if name.eq_ignore_ascii_case("overlaps_nucleus") {
        ui.horizontal_wrapped(|ui| {
            key(ui, BOTH, tr("核内", "Nuclear"));
            key(ui, CHANGED, tr("核外", "Extranuclear"));
            key(ui, MISSING, tr("缺失", "Missing"));
        });
    } else if name.eq_ignore_ascii_case("qv") {
        ui.horizontal_wrapped(|ui| {
            key(ui, 6, "QV 20");
            key(ui, 255, "QV ≥ 40");
            key(ui, MISSING, tr("缺失", "Missing"));
        });
    } else {
        ui.horizontal_wrapped(|ui| {
            if assignment(name) {
                key(ui, UNASSIGNED, tr("未分配", "Unassigned"));
            }
            key(ui, MISSING, tr("缺失", "Missing"));
        });
        ui.weak(tr("颜色可重复，悬停查看原值", "Colors repeat. Hover for exact values."));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn assignments_have_independent_namespaces() {
        assert_eq!(compare("1", "2", false), BOTH);
        assert_eq!(compare("1", "2", true), CHANGED);
        assert_eq!(compare("", "UNASSIGNED", true), MISSING);
        assert_eq!(compare("UNASSIGNED", "unassigned", true), UNASSIGNED);
        assert_eq!(compare("0", "UNASSIGNED", false), FIRST);
        assert_eq!(compare("UNASSIGNED", "0", false), SECOND);
    }
}
