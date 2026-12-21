//! 细胞分割检查器：把原始表达、染色和细胞边界叠在一起，由人判断分割是否正确。

// Windows 上双击启动时不弹出控制台窗口。
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod app;
mod canvas;
mod gpu;
mod import;
mod language;
mod review;
mod tiles;

use std::path::PathBuf;

use eframe::egui;
use isov_core::display;

const HELP: &str = "\
isov-viewer: check cell segmentation by eye

USAGE
  isov-viewer [FILE] [--genes A,B,...] [--markers NAME:A,B,...] [--color-by COLUMN]
              [--colors C1,C2,...] [--cells LAYER] [--cells-style contour|mask|both]
              [--cells-color COLOR] [--center X,Y] [--size UM] [--rotate DEGREES]

  FILE        a .isov file, a view saved as .json, or raw platform data to import.
              Options given with a view are applied on top of it
  --genes     genes to show, one color each
  --markers   genes to show together in one color; repeatable
  --colors    color codes such as '#FF0000', for --genes and then --markers in order
  --cells     boundary layer to show (default: the first one)
  --overlay   second boundary layer, drawn as an outline
  --transcript-color   molecule metadata column to display
  --compare-assignment second assignment column (compare assigned/unassigned status)
  --shared-cell-ids    also compare cell identifiers in a shared namespace
  --cells-style   contour (default), mask, or both
  --cells-color   color code of the boundaries
  --color-by  cell metadata column that colors the cells
  --center    position in micrometers to look at
  --size      height of the view in micrometers (default 100)
  --rotate    turn the slide clockwise; coordinates stay those of the file

The interface is in English or Chinese. It follows the system language until you switch it at the top
of the window, which is remembered. ISOV_LANG=en or ISOV_LANG=zh overrides both.";

#[derive(Default)]
pub struct Start {
    pub file: Option<PathBuf>,
    pub genes: Vec<String>,
    pub center: Option<[f64; 2]>,
    pub size: Option<f64>,
    pub markers: Vec<String>,
    /// 依次对应 `genes` 和 `markers`。
    pub colors: Vec<[u8; 3]>,
    pub cells: Option<String>,
    pub overlay: Option<String>,
    pub transcript_color: Option<String>,
    pub compare_assignment: Option<String>,
    pub shared_cell_ids: bool,
    /// 是否画轮廓、是否填充。
    pub cells_style: Option<[bool; 2]>,
    pub cells_color: Option<[u8; 3]>,
    pub color_by: Option<String>,
    /// 度，顺时针。
    pub rotate: Option<f64>,
}

fn parse(args: impl Iterator<Item = String>) -> Result<Start, String> {
    let mut start = Start::default();
    let mut args = args;
    while let Some(a) = args.next() {
        let mut value = || args.next().ok_or(format!("{a} needs a value"));
        let number = |s: &str| s.trim().parse::<f64>().map_err(|e| format!("{s:?}: {e}"));
        let color = |s: &str| display::parse_color(s).ok_or(format!("{s:?} is not a color code such as #FF0000"));
        match a.as_str() {
            "--genes" => start.genes = value()?.split(',').map(|g| g.trim().to_owned()).collect(),
            "--center" => {
                let v = value()?;
                let (x, y) = v.split_once(',').ok_or("--center needs X,Y")?;
                start.center = Some([number(x)?, number(y)?]);
            }
            "--markers" => {
                let v = value()?;
                isov_core::markers::split_set(&v).ok_or("--markers needs NAME:GENE,GENE,...")?;
                start.markers.push(v);
            }
            "--colors" => start.colors = value()?.split(',').map(color).collect::<Result<_, _>>()?,
            "--cells" => start.cells = Some(value()?),
            "--overlay" => start.overlay = Some(value()?),
            "--transcript-color" => start.transcript_color = Some(value()?),
            "--compare-assignment" => start.compare_assignment = Some(value()?),
            "--shared-cell-ids" => start.shared_cell_ids = true,
            "--cells-style" => {
                start.cells_style = Some(display::cell_style(&value()?).ok_or("--cells-style is contour, mask or both")?);
            }
            "--cells-color" => start.cells_color = Some(color(&value()?)?),
            "--color-by" => start.color_by = Some(value()?),
            "--rotate" => {
                start.rotate = Some(number(&value()?).ok().filter(|d| d.is_finite()).ok_or("--rotate needs degrees")?);
            }
            "--size" => start.size = Some(number(&value()?)?).filter(|s| *s > 0.0),
            s if s.starts_with("--") => return Err(format!("unknown option {s}")),
            _ => start.file = Some(a.into()),
        }
    }
    if start.colors.len() > start.genes.len() + start.markers.len() {
        return Err("--colors has more colors than there are --genes and --markers".into());
    }
    if start.compare_assignment.is_some() && start.transcript_color.is_none() {
        return Err("--compare-assignment requires --transcript-color".into());
    }
    if start.shared_cell_ids && start.compare_assignment.is_none() {
        return Err("--shared-cell-ids requires --compare-assignment".into());
    }
    Ok(start)
}

fn main() -> eframe::Result {
    language::init();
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
        let s = p("a.isov --markers T:CD3D,TRAC --markers B:MS4A1 --rotate -30 --color-by leiden").unwrap();
        assert_eq!((s.markers.len(), s.rotate, s.color_by.as_deref()), (2, Some(-30.0), Some("leiden")));
        assert!(p("--markers CD3D").is_err() && p("--rotate x").is_err());
        let s = p("a.isov --colors #ff0000,0f0 --genes A,B --cells-style mask --cells-color #FFFF00 --cells x").unwrap();
        assert_eq!((s.colors.as_slice(), s.cells_style), (&[[255, 0, 0], [0, 255, 0]][..], Some([false, true])));
        assert!(p("--genes A --colors #f00,#0f0").is_err() && p("--genes A --colors red").is_err() && p("--cells-style x").is_err());
        assert!(p("--center 10").is_err() && p("--nope").is_err());
    }
}
