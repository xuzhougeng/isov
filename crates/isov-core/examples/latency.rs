//! 测量交互路径的延迟：打开文件、切换基因、看全片、看 100 µm 局部。
//!
//! cargo run --release --example latency -- FILE.isov
//!
//! 每个基因只访问一次，读的范围与界面在 1400 × 900 画布上请求的一致。HDF5 分块会并行解压。

use std::time::Instant;

use isov_core::{IsovFile, display};

const CANVAS: [f64; 2] = [1400.0, 900.0];

fn report(name: &str, mut ms: Vec<f64>) {
    ms.sort_by(f64::total_cmp);
    let at = |q: f64| ms[((ms.len() - 1) as f64 * q) as usize];
    println!("{{\"step\":\"{name}\",\"n\":{},\"median_ms\":{:.2},\"p95_ms\":{:.2},\"max_ms\":{:.2}}}", ms.len(), at(0.5), at(0.95), at(1.0));
}

fn main() -> anyhow::Result<()> {
    let path = std::env::args().nth(1).expect("usage: latency FILE.isov");
    let ms = |t: Instant| t.elapsed().as_secs_f64() * 1e3;
    let t = Instant::now();
    let f = IsovFile::open(path.as_ref())?;
    report("open", vec![ms(t)]);

    let g = f.geometry;
    let mut order: Vec<u32> = (0..f.genes.len() as u32).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(f.genes[i as usize].total));
    let tail: Vec<u32> = order[10..].iter().step_by((order.len() / 100).max(1)).copied().collect();

    // 读取视野内的全部表达，返回画到屏幕上的点数。
    let view = |gene: u32, center: [f64; 2], px_per_um: f64| -> anyhow::Result<usize> {
        let index = f.gene_index(gene)?;
        let level = display::expression_level(&g, px_per_um, f.top_level());
        let node = g.tile_size as f64 * (1u64 << level) as f64 * g.unit_um;
        let range = |k: usize, n: u32| {
            let at = |v: f64| ((v - g.origin_um[k]) / node).floor().max(0.0) as u32;
            let half = CANVAS[k] / 2.0 / px_per_um;
            let last = ((n as f64 * g.unit_um / node).ceil() as u32).max(1) - 1;
            at(center[k] - half).min(last)..=at(center[k] + half).min(last)
        };
        let mut n = 0;
        for y in range(1, f.height) {
            for x in range(0, f.width) {
                n += f.bins(&index, level, x, y)?.len();
            }
        }
        Ok(n)
    };
    let size = f.size_um();
    let middle = [0, 1].map(|k| g.origin_um[k] + size[k] / 2.0);
    let whole = (CANVAS[0] / size[0]).min(CANVAS[1] / size[1]);
    for (name, genes) in [("top10", &order[..order.len().min(10)]), ("typical", &tail[..])] {
        for (what, scale) in [("whole_slide", whole), ("roi_100um", CANVAS[1] / 100.0)] {
            let mut times = Vec::new();
            for &i in genes {
                let t = Instant::now();
                view(i, middle, scale)?;
                times.push(ms(t));
            }
            report(&format!("{what}_{name}"), times);
        }
    }
    Ok(())
}
