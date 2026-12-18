//! 细胞分割检查器：把原始表达、染色和细胞边界叠在一起，由人判断分割是否正确。

// Windows 上双击启动时不弹出控制台窗口。
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod app;
mod canvas;
mod gpu;
mod import;
mod tiles;

use std::path::PathBuf;

use eframe::egui;

const HELP: &str = "\
isov-viewer: check cell segmentation by eye

USAGE
  isov-viewer [FILE] [--genes A,B,...] [--center X,Y] [--size UM]

  FILE      a .isov file, or raw platform data to import
  --genes   genes to show
  --center  position in micrometers to look at
  --size    height of the view in micrometers (default 100)

The interface follows the system language; set ISOV_LANG=en or ISOV_LANG=zh to override.";

#[derive(Default)]
pub struct Start {
    pub file: Option<PathBuf>,
    pub genes: Vec<String>,
    pub center: Option<[f64; 2]>,
    pub size: Option<f64>,
}

fn parse(args: impl Iterator<Item = String>) -> Result<Start, String> {
    let mut start = Start::default();
    let mut args = args;
    while let Some(a) = args.next() {
        let mut value = || args.next().ok_or(format!("{a} needs a value"));
        let number = |s: &str| s.trim().parse::<f64>().map_err(|e| format!("{s:?}: {e}"));
        match a.as_str() {
            "--genes" => start.genes = value()?.split(',').map(|g| g.trim().to_owned()).collect(),
            "--center" => {
                let v = value()?;
                let (x, y) = v.split_once(',').ok_or("--center needs X,Y")?;
                start.center = Some([number(x)?, number(y)?]);
            }
            "--size" => start.size = Some(number(&value()?)?).filter(|s| *s > 0.0),
            s if s.starts_with("--") => return Err(format!("unknown option {s}")),
            _ => start.file = Some(a.into()),
        }
    }
    Ok(start)
}

fn main() -> eframe::Result {
    let language = std::env::var("ISOV_LANG").ok().or_else(sys_locale::get_locale);
    let zh = language.is_none_or(|l| l.starts_with("zh"));
    isov_core::lang::set_chinese(zh);
    if std::env::args().any(|a| a == "--help" || a == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let start = match parse(std::env::args().skip(1)) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("{e}\n\n{HELP}");
            std::process::exit(2);
        }
    };
    let mut options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default().with_inner_size([1280.0, 820.0]).with_min_inner_size([760.0, 480.0]),
        ..Default::default()
    };
    if std::env::var_os("ISOV_FPS").is_some() {
        options.viewport = options.viewport.with_maximized(true);
    }
    // 测帧率时可以关掉垂直同步，看渲染本身的余量。
    if std::env::var("ISOV_FPS").is_ok_and(|v| v == "uncapped") {
        options.wgpu_options.surface.present_mode = eframe::wgpu::PresentMode::AutoNoVsync;
    }
    eframe::run_native("iSOV", options, Box::new(|cc| Ok(Box::new(app::App::new(cc, start)?))))
}

#[cfg(test)]
mod tests {
    #[test]
    fn arguments() {
        let p = |s: &str| super::parse(s.split(' ').map(str::to_owned));
        let s = p("a.isov --genes CD3D,TRAC --center 10,20.5 --size 80").unwrap();
        assert_eq!((s.genes.len(), s.center, s.size), (2, Some([10.0, 20.5]), Some(80.0)));
        assert!(p("--center 10").is_err() && p("--nope").is_err());
    }
}
