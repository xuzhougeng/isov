//! 分割 mask：标签图（每个细胞一个值）或二值图（0/1、0/255）。
//!
//! 自上而下扫描，只保留还没结束的细胞，所以整张 mask 不需要装入内存。

use std::collections::HashMap;
use std::path::Path;

use anyhow::{Result, ensure};
use isov_core::lang::tr;
use isov_core::{Affine, Polygon, Progress, SegmentationWriter};

use crate::image::{Pixels, Rows};

/// 一行内同值的连续像素 `[x0, x1)`。
#[derive(Clone, Copy)]
struct Run {
    y: u32,
    x0: u32,
    x1: u32,
}

struct Part {
    label: u32,
    runs: Vec<Run>,
    last_row: u32,
}

#[derive(Default)]
struct Tracer {
    parts: HashMap<u32, Part>,
    next: u32,
    above: Vec<(Run, u32)>,
    line: Vec<u32>,
    /// 每一行角点上，三块以上区域交汇处的 x。相邻细胞的公共边界在这些点之间
    /// 是同一条线，分段简化后两侧仍然完全重合。
    junctions: Vec<Vec<u32>>,
}

impl Tracer {
    /// 处理一行，返回在上一行就已经结束的细胞。
    fn row(&mut self, y: u32, line: &[u32]) -> Vec<Part> {
        let mut here: Vec<(Run, u32)> = Vec::new();
        let mut x = 0;
        let mut from = 0;
        while x < line.len() {
            let label = line[x];
            let x0 = x;
            while x < line.len() && line[x] == label {
                x += 1;
            }
            if label == 0 {
                continue;
            }
            let run = Run { y, x0: x0 as u32, x1: x as u32 };
            while from < self.above.len() && self.above[from].0.x1 <= run.x0 {
                from += 1;
            }
            let mut owner: Option<u32> = None;
            let mut i = from;
            while i < self.above.len() && self.above[i].0.x0 < run.x1 {
                let other = self.above[i].1;
                if self.parts[&other].label == label && owner != Some(other) {
                    owner = Some(match owner {
                        None => other,
                        Some(mine) => self.join(mine, other, &mut here),
                    });
                }
                i += 1;
            }
            let id = owner.unwrap_or_else(|| {
                self.next += 1;
                self.parts.insert(self.next, Part { label, runs: Vec::new(), last_row: y });
                self.next
            });
            let part = self.parts.get_mut(&id).unwrap();
            part.runs.push(run);
            part.last_row = y;
            here.push((run, id));
        }
        self.above = here;
        self.meet(line);
        self.take(|p| p.last_row < y)
    }

    fn meet(&mut self, line: &[u32]) {
        self.line.resize(line.len(), 0);
        let (mut a, mut c) = (0, 0);
        let mut found = Vec::new();
        for x in 0..=line.len() {
            let (b, d) = if x < line.len() { (self.line[x], line[x]) } else { (0, 0) };
            let edges = (a != b) as u32 + (b != d) as u32 + (d != c) as u32 + (c != a) as u32;
            if edges > 2 {
                found.push(x as u32);
            }
            (a, c) = (b, d);
        }
        self.junctions.push(found);
        self.line.copy_from_slice(line);
    }

    /// 图像结束：下方视为空白，收尾所有细胞。
    fn end(&mut self) -> Vec<Part> {
        self.meet(&vec![0; self.line.len()]);
        self.take(|_| true)
    }

    fn is_junction(&self, p: [i32; 2]) -> bool {
        self.junctions[p[1] as usize].binary_search(&(p[0] as u32)).is_ok()
    }

    /// 两个部分在这一行相遇，合并成较大的那个。
    fn join(&mut self, a: u32, b: u32, here: &mut [(Run, u32)]) -> u32 {
        let (keep, gone) = if self.parts[&a].runs.len() >= self.parts[&b].runs.len() { (a, b) } else { (b, a) };
        let moved = self.parts.remove(&gone).unwrap();
        let part = self.parts.get_mut(&keep).unwrap();
        part.runs.extend(moved.runs);
        part.last_row = part.last_row.max(moved.last_row);
        for (_, id) in self.above.iter_mut().chain(here) {
            if *id == gone {
                *id = keep;
            }
        }
        keep
    }

    fn take(&mut self, done: impl Fn(&Part) -> bool) -> Vec<Part> {
        let ids: Vec<u32> = self.parts.iter().filter(|(_, p)| done(p)).map(|(i, _)| *i).collect();
        let mut out: Vec<Part> = ids.iter().map(|i| self.parts.remove(i).unwrap()).collect();
        out.sort_by_key(|p| p.runs.iter().map(|r| (r.y, r.x0)).min());
        out
    }
}

/// 沿像素边缘走一圈得到外轮廓。坐标是像素角点，`true` 表示不能简化掉的交汇点。
fn outline(runs: &[Run], is_junction: impl Fn([i32; 2]) -> bool) -> Vec<([i32; 2], bool)> {
    let x_min = runs.iter().map(|r| r.x0).min().unwrap() as i32;
    let x_max = runs.iter().map(|r| r.x1).max().unwrap() as i32;
    let y_min = runs.iter().map(|r| r.y).min().unwrap() as i32;
    let y_max = runs.iter().map(|r| r.y).max().unwrap() as i32;
    let w = (x_max - x_min) as usize;
    let mut bits = vec![false; w * (y_max - y_min + 1) as usize];
    for r in runs {
        let row = (r.y as i32 - y_min) as usize * w;
        bits[row + (r.x0 as i32 - x_min) as usize..row + (r.x1 as i32 - x_min) as usize].fill(true);
    }
    let inside = |x: i32, y: i32| {
        (0..w as i32).contains(&x) && y >= 0 && bits.get(y as usize * w + x as usize).copied().unwrap_or(false)
    };
    // 从最上一行最左的像素的左上角出发，像素始终在前进方向右侧。
    let start = [(0..w as i32).find(|&x| inside(x, 0)).unwrap(), 0];
    const STEP: [[i32; 2]; 4] = [[1, 0], [0, 1], [-1, 0], [0, -1]];
    // 朝向 d 时，前方左右两个像素相对于当前角点的位置。
    const LEFT: [[i32; 2]; 4] = [[0, -1], [0, 0], [-1, 0], [-1, -1]];
    const RIGHT: [[i32; 2]; 4] = [[0, 0], [-1, 0], [-1, -1], [0, -1]];
    let (mut at, mut d) = (start, 0usize);
    let global = |p: [i32; 2]| [p[0] + x_min, p[1] + y_min];
    let mut pts = vec![(global(start), is_junction(global(start)))];
    loop {
        at = [at[0] + STEP[d][0], at[1] + STEP[d][1]];
        let look = |o: [i32; 2]| inside(at[0] + o[0], at[1] + o[1]);
        // 区域是 4 连通的，对角相接时优先右转，不跨到另一块。
        let turn = if !look(RIGHT[d]) {
            (d + 1) % 4
        } else if look(LEFT[d]) {
            (d + 3) % 4
        } else {
            d
        };
        if at == start {
            break;
        }
        let fixed = is_junction(global(at));
        if turn != d || fixed {
            pts.push((global(at), fixed));
            d = turn;
        }
    }
    pts
}

/// 把外轮廓在交汇点处分段，每段单独简化。容差小于一个像素，只去掉锯齿。
fn simplify(pts: &[([i32; 2], bool)], tolerance: f64) -> Vec<[i32; 2]> {
    let all = || pts.iter().map(|p| p.0).collect::<Vec<_>>();
    let mut ring = pts.to_vec();
    let first = pts.iter().position(|p| p.1).unwrap_or(0);
    ring.rotate_left(first);
    ring.push(ring[0]);
    let ends: Vec<usize> = (1..ring.len()).filter(|&i| ring[i].1 || i == ring.len() - 1).collect();
    let mut out = Vec::new();
    let mut a = 0;
    for b in ends {
        let mut arc: Vec<[i32; 2]> = ring[a..=b].iter().map(|p| p.0).collect();
        // 两侧的细胞走向相反，统一方向后结果才会逐点相同。
        let flip = arc[0] > arc[arc.len() - 1];
        if flip {
            arc.reverse();
        }
        let mut kept = simplify_arc(&arc, tolerance);
        if flip {
            kept.reverse();
        }
        kept.pop();
        out.extend(kept);
        a = b;
    }
    if out.len() < 3 { all() } else { out }
}

/// Douglas–Peucker，两端点保留。首尾相同时先在最远点断开。
fn simplify_arc(arc: &[[i32; 2]], tolerance: f64) -> Vec<[i32; 2]> {
    let last = arc.len() - 1;
    let dist2 = |a: [i32; 2], b: [i32; 2]| ((a[0] - b[0]) as f64).powi(2) + ((a[1] - b[1]) as f64).powi(2);
    let mut keep = vec![false; arc.len()];
    (keep[0], keep[last]) = (true, true);
    let mut stack = vec![(0, last)];
    if arc[0] == arc[last] {
        let far = (0..last).max_by(|&i, &j| dist2(arc[0], arc[i]).total_cmp(&dist2(arc[0], arc[j]))).unwrap_or(0);
        keep[far] = true;
        stack = vec![(0, far), (far, last)];
    }
    while let Some((a, b)) = stack.pop() {
        let (p, q) = (arc[a], arc[b]);
        let (dx, dy) = ((q[0] - p[0]) as f64, (q[1] - p[1]) as f64);
        let len = dx.hypot(dy).max(1e-9);
        let off = |i: usize| ((arc[i][0] - p[0]) as f64 * dy - (arc[i][1] - p[1]) as f64 * dx).abs() / len;
        if let Some(i) = (a + 1..b).max_by(|&i, &j| off(i).total_cmp(&off(j)))
            && off(i) > tolerance
        {
            keep[i] = true;
            stack.extend([(a, i), (i, b)]);
        }
    }
    arc.iter().zip(&keep).filter(|(_, k)| **k).map(|(p, _)| *p).collect()
}

pub fn import(path: &Path, to_um: Affine, out: &mut SegmentationWriter, progress: &Progress) -> Result<()> {
    // 二值图只有一个非零值，此时按连通区域区分细胞。
    let mut tracer = Tracer::default();
    let mut rows = Rows::open(path)?;
    ensure!(
        rows.channels == 1,
        "{}",
        tr("分割 mask 应是单通道图像，这是彩色图", "a segmentation mask must have one channel; this is a color image")
    );
    let mut first = 0u32;
    let mut binary = true;
    let mut cells: Vec<(u32, Vec<[i32; 2]>)> = Vec::new();
    let mut y = 0u32;
    let mut line = vec![0u32; rows.width];
    let mut finish = |parts: Vec<Part>, t: &Tracer| {
        for p in parts {
            cells.push((p.label, simplify(&outline(&p.runs, |c| t.is_junction(c)), 0.75)));
        }
    };
    while let Some(band) = rows.next()? {
        let n = match &band {
            Pixels::U8(v) => v.len(),
            Pixels::U16(v) => v.len(),
            Pixels::U32(v) => v.len(),
        } / rows.width;
        for r in 0..n {
            let at = r * rows.width..(r + 1) * rows.width;
            match &band {
                Pixels::U8(v) => line.iter_mut().zip(&v[at]).for_each(|(d, s)| *d = *s as u32),
                Pixels::U16(v) => line.iter_mut().zip(&v[at]).for_each(|(d, s)| *d = *s as u32),
                Pixels::U32(v) => line.copy_from_slice(&v[at]),
            }
            if binary {
                for &v in line.iter().filter(|v| **v != 0) {
                    if first == 0 {
                        first = v;
                    }
                    binary &= v == first;
                }
            }
            let done = tracer.row(y, &line);
            finish(done, &tracer);
            y += 1;
        }
        progress.report(tr("读取细胞边界", "Reading cell boundaries"), y as f32 / rows.height as f32)?;
    }
    let done = tracer.end();
    finish(done, &tracer);
    for (i, (label, pts)) in cells.into_iter().enumerate() {
        out.push(Polygon {
            id: if binary { (i + 1).to_string() } else { label.to_string() },
            points: pts.iter().map(|p| to_um.apply(p[0] as f64, p[1] as f64).map(|v| v as f32)).collect(),
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn area(p: &[([i32; 2], bool)]) -> i32 {
        (0..p.len()).map(|i| (p[i].0, p[(i + 1) % p.len()].0)).map(|(a, b)| a[0] * b[1] - b[0] * a[1]).sum::<i32>() / 2
    }

    fn trace(img: &[&str]) -> Vec<(u32, Vec<([i32; 2], bool)>, usize)> {
        let mut t = Tracer::default();
        let mut out = Vec::new();
        for (y, row) in img.iter().enumerate() {
            let line: Vec<u32> = row.bytes().map(|b| (b - b'0') as u32).collect();
            out.extend(t.row(y as u32, &line));
        }
        out.extend(t.end());
        out.iter()
            .map(|p| (p.label, outline(&p.runs, |c| t.is_junction(c)), p.runs.iter().map(|r| (r.x1 - r.x0) as usize).sum()))
            .collect()
    }

    #[test]
    fn outline_encloses_exactly_the_pixels() {
        let got = trace(&["0000000", "0110220", "0111220", "0010000", "0000003"]);
        assert_eq!(got.len(), 3);
        for (_, pts, pixels) in &got {
            assert_eq!(area(pts), *pixels as i32);
        }
        let mut labels: Vec<u32> = got.iter().map(|g| g.0).collect();
        labels.sort();
        assert_eq!(labels, [1, 2, 3]);
    }

    #[test]
    fn u_shape_joins_and_diagonal_stays_apart() {
        let u = trace(&["10001", "10001", "11111"]);
        assert_eq!((u.len(), area(&u[0].1)), (1, 9));
        assert_eq!(trace(&["100", "010", "001"]).len(), 3);
    }

    #[test]
    fn touching_labels_stay_separate() {
        let got = trace(&["1122", "1122"]);
        assert_eq!(got.len(), 2);
        assert!(got.iter().all(|g| area(&g.1) == 4 && g.1.len() == 4), "{got:?}");
    }

    #[test]
    fn simplify_stays_within_a_pixel() {
        let disk: Vec<String> = (0..41)
            .map(|y: i32| (0..41).map(|x: i32| if (x - 20).pow(2) + (y - 20).pow(2) <= 324 { '1' } else { '0' }).collect())
            .collect();
        let got = trace(&disk.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        let s = simplify(&got[0].1, 0.75);
        assert!(s.len() < got[0].1.len() / 2);
        let s: Vec<_> = s.into_iter().map(|p| (p, false)).collect();
        let (a, b) = (area(&s) as f64, got[0].2 as f64);
        assert!((a - b).abs() / b < 0.04, "{a} {b}");
    }

    #[test]
    fn neighbours_share_the_simplified_boundary() {
        // 五个种子的最近邻划分，外圈是空白：每条内部边必须被两侧各走一次，方向相反。
        let seeds = [(12, 10), (30, 14), (20, 30), (38, 34), (8, 38)];
        let img: Vec<String> = (0..48)
            .map(|y: i32| {
                (0..48)
                    .map(|x: i32| {
                        let d = |s: &(i32, i32)| (s.0 - x).pow(2) + (s.1 - y).pow(2);
                        let i = (0..5).min_by_key(|&i| d(&seeds[i])).unwrap();
                        if d(&seeds[i]) < 180 { (b'1' + i as u8) as char } else { '0' }
                    })
                    .collect()
            })
            .collect();
        let got = trace(&img.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        assert_eq!(got.len(), 5);
        let total: i32 = got.iter().map(|g| g.2 as i32).sum();
        let mut edges = std::collections::HashMap::new();
        for g in &got {
            let s = simplify(&g.1, 0.75);
            for i in 0..s.len() {
                let (a, b) = (s[i], s[(i + 1) % s.len()]);
                *edges.entry((a.min(b), a.max(b))).or_insert(0i32) += if a < b { 1 } else { -1 };
            }
        }
        let shared = edges.values().filter(|v| **v == 0).count();
        assert!(shared >= 6 && edges.values().all(|v| v.abs() <= 1), "{shared}");
        // 抵消公共边后剩下的外圈围出的面积，应与全部像素数一致。
        let outer: i32 = edges.iter().map(|((a, b), v)| v * (a[0] * b[1] - b[0] * a[1])).sum::<i32>() / 2;
        assert!((outer - total).abs() * 25 < total, "{outer} {total}");
    }
}
