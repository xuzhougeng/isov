//! 界面语言。依次看环境变量 `ISOV_LANG`、上次在界面里的选择、系统语言。
//! 文字本身是中英两份，写在使用处，见 `isov_core::lang`。

use std::path::PathBuf;

use eframe::egui;
use isov_core::lang::{is_chinese, set_chinese, tr};

/// 中文标签（zh、zh-CN、zh_TW…）用中文，其他语言和读不到语言时用英文。
fn choose(candidates: [Option<String>; 3]) -> bool {
    let tag = candidates.into_iter().flatten().find(|t| !t.trim().is_empty()).unwrap_or_default();
    tag.trim().to_lowercase().starts_with("zh")
}

pub fn init() {
    let saved = file().and_then(|p| std::fs::read_to_string(p).ok());
    set_chinese(choose([std::env::var("ISOV_LANG").ok(), saved, sys_locale::get_locale()]));
}

/// 记住选择的文件。
fn file() -> Option<PathBuf> {
    let var = |k: &str| std::env::var_os(k).filter(|v| !v.is_empty()).map(PathBuf::from);
    let dir = if cfg!(test) {
        Some(std::env::temp_dir().join(format!("isov-language-{}", std::process::id())))
    } else if cfg!(windows) {
        var("APPDATA")
    } else if cfg!(target_os = "macos") {
        var("HOME").map(|h| h.join("Library/Application Support"))
    } else {
        var("XDG_CONFIG_HOME").or_else(|| var("HOME").map(|h| h.join(".config")))
    };
    Some(dir?.join("iSOV").join("language"))
}

/// 切换按钮，写着要换成的语言，靠右放在当前这一行。
pub fn switch(ui: &mut egui::Ui) {
    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
        let text = egui::RichText::new(tr("English", "中文")).color(ui.visuals().weak_text_color());
        if ui.add(egui::Button::new(text).frame(false)).on_hover_text(tr("Switch the interface to English", "切换到中文界面")).clicked() {
            set_chinese(!is_chinese());
            // 记不住只影响下次打开，不值得打断用户。
            if let Some(p) = file() {
                let _ = std::fs::create_dir_all(p.parent().unwrap());
                let _ = std::fs::write(p, tr("zh", "en"));
            }
            ui.ctx().request_repaint();
        }
    });
}

/// 语言是全局的：会用到界面文字的测试先拿这把锁，从英文开始。
#[cfg(test)]
pub fn lock_english() -> std::sync::MutexGuard<'static, ()> {
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let guard = LOCK.lock().unwrap_or_else(|e| e.into_inner());
    set_chinese(false);
    guard
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Start, app::App};
    use egui_kittest::{Harness, kittest::Queryable};

    #[test]
    fn order_and_fallback() {
        let pick = |v: [&str; 3]| choose(v.map(|s| (!s.is_empty()).then(|| s.to_owned())));
        assert!(pick(["zh", "en", "en-US"]) && !pick(["en", "zh", "zh-CN"]));
        assert!(pick(["", "zh", "en-US"]) && !pick(["", "en", "zh-Hans-CN"]));
        assert!(pick(["", "", "zh_TW.UTF-8"]) && !pick(["", "", "fr-FR"]) && !pick(["", "", ""]));
    }

    /// 点一下当场换语言，并且记住。
    #[test]
    fn switch_at_runtime() {
        let _lang = lock_english();
        let mut h = Harness::builder().wgpu().build_eframe(|cc| App::new(cc, Start::default()).unwrap());
        let saved = || std::fs::read_to_string(file().unwrap()).unwrap();
        h.step();
        h.get_by_label("Import raw data…");
        h.get_by_label("中文").click();
        h.step();
        h.step();
        h.get_by_label("导入原始数据…");
        assert_eq!(saved(), "zh");
        h.get_by_label("English").click();
        h.step();
        h.step();
        h.get_by_label("Import raw data…");
        assert_eq!(saved(), "en");
        std::fs::remove_dir_all(file().unwrap().ancestors().nth(2).unwrap()).unwrap();
    }
}
