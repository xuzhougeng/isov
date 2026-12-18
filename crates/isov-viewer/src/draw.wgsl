// 几种图元共用一个 uniform：点（表达）、贴图（图像和总表达）、线段（细胞边界）、
// 填色（细胞内部：放大时是多边形，看全片时每个细胞一个圆点）。
// 位置以画布左上角为原点，单位是物理像素。

struct Draw {
    origin: vec2f,
    basis_x: vec2f,
    basis_y: vec2f,
    canvas: vec2f,
    color: vec4f,
    // 贴图：纹理范围    点：只画这个范围内的格子 [x0, y0, x1, y1)
    uv: vec4f,
    // 点：半径、满量程、是否圆形    贴图：模式、增益    线：半宽    细胞圆点：半径
    params: vec4f,
}

@group(0) @binding(0) var<uniform> d: Draw;
@group(1) @binding(0) var tex: texture_2d<f32>;
@group(1) @binding(1) var samp: sampler;

fn place(px: vec2f) -> vec4f {
    let ndc = px / d.canvas * 2.0 - 1.0;
    return vec4f(ndc.x, -ndc.y, 0.0, 1.0);
}

fn to_px(p: vec2f) -> vec2f {
    return d.origin + d.basis_x * p.x + d.basis_y * p.y;
}

fn corner(i: u32) -> vec2f {
    return vec2f(f32(i & 1u), f32(i >> 1u));
}

struct Point {
    @builtin(position) pos: vec4f,
    @location(0) offset: vec2f,
    @location(1) @interpolate(flat) alpha: f32,
}

@vertex
fn point_vs(@builtin(vertex_index) i: u32, @location(0) bin: vec2u, @location(1) count: u32) -> Point {
    var out: Point;
    out.offset = (corner(i) * 2.0 - 1.0) * (d.params.x + 1.0);
    // 切片旋转时，方形的捕获点跟着转。
    let right = normalize(d.basis_x);
    let turned = right * out.offset.x + vec2f(-right.y, right.x) * out.offset.y;
    out.pos = place(to_px(vec2f(bin) + 0.5) + turned);
    let at = vec2f(bin);
    if any(at + 1.0 <= d.uv.xy) || any(at >= d.uv.zw) {
        // 四个角落在同一处，什么也不画。
        out.pos = vec4f(2.0, 2.0, 0.0, 1.0);
    }
    // 与 isov_core::display::intensity 保持一致。
    out.alpha = 0.45 + 0.55 * sqrt(min(f32(count) / d.params.y, 1.0));
    return out;
}

@fragment
fn point_fs(p: Point) -> @location(0) vec4f {
    let square = max(abs(p.offset.x), abs(p.offset.y));
    let dist = select(square, length(p.offset), d.params.z > 0.5);
    let a = clamp(d.params.x + 0.5 - dist, 0.0, 1.0) * p.alpha * d.color.a;
    return vec4f(d.color.rgb * a, a);
}

struct Image {
    @builtin(position) pos: vec4f,
    @location(0) uv: vec2f,
}

@vertex
fn image_vs(@builtin(vertex_index) i: u32) -> Image {
    var out: Image;
    let c = corner(i);
    out.pos = place(to_px(c));
    out.uv = mix(d.uv.xy, d.uv.zw, c);
    return out;
}

@fragment
fn image_fs(p: Image) -> @location(0) vec4f {
    // 放大后如实显示每个像素，只在像素交界处做一个屏幕像素宽的过渡；缩小时等同线性插值。
    let size = vec2f(textureDimensions(tex));
    let at = p.uv * size;
    let edge = floor(at + 0.5);
    let soft = clamp((at - edge) / min(fwidth(at), vec2f(1.0)), vec2f(-0.5), vec2f(0.5));
    let t = textureSample(tex, samp, (edge + soft) / size);
    let a = d.color.a;
    if d.params.x < 0.5 {
        let v = min(t.r * d.params.y, 1.0);
        return vec4f(d.color.rgb * v * a, a);
    }
    if d.params.x < 1.5 {
        return vec4f(min(t.rgb * d.params.y, vec3f(1.0)) * a, a);
    }
    // 总表达：以透明度叠加，空白处不遮挡下层。
    let v = t.r * a;
    return vec4f(d.color.rgb * v, v);
}

struct Line {
    @builtin(position) pos: vec4f,
    @location(0) across: f32,
}

@vertex
fn line_vs(@builtin(vertex_index) i: u32, @location(0) a: vec2f, @location(1) b: vec2f) -> Line {
    let pa = to_px(a);
    let pb = to_px(b);
    let along = normalize(pb - pa + vec2f(1e-6, 0.0));
    let c = corner(i) * 2.0 - 1.0;
    let half = d.params.x + 1.0;
    var out: Line;
    out.across = c.y * half;
    // 两端各延伸半个线宽，拐角处不留缺口。
    let end = mix(pa, pb, f32(i & 1u)) + along * c.x * d.params.x;
    out.pos = place(end + vec2f(-along.y, along.x) * out.across);
    return out;
}

@fragment
fn line_fs(p: Line) -> @location(0) vec4f {
    let a = clamp(d.params.x + 0.5 - abs(p.across), 0.0, 1.0) * d.color.a;
    return vec4f(d.color.rgb * a, a);
}

// 细胞填色。slot 是 256 色表里的位置，隐藏的分类在表里是全透明。填成同一个颜色时色表全白。
struct Cell {
    @builtin(position) pos: vec4f,
    @location(0) offset: vec2f,
    @location(1) @interpolate(flat) slot: u32,
}

@vertex
fn fill_vs(@location(0) at: vec2f, @location(1) slot: u32) -> Cell {
    return Cell(place(to_px(at)), vec2f(0.0), slot);
}

@fragment
fn fill_fs(p: Cell) -> @location(0) vec4f {
    let c = textureLoad(tex, vec2u(p.slot, 0u), 0);
    let a = c.a * d.color.a;
    return vec4f(c.rgb * d.color.rgb * a, a);
}

@vertex
fn dot_vs(@builtin(vertex_index) i: u32, @location(0) at: vec2f, @location(1) slot: u32) -> Cell {
    let offset = (corner(i) * 2.0 - 1.0) * (d.params.x + 1.0);
    return Cell(place(to_px(at) + offset), offset, slot);
}

@fragment
fn dot_fs(p: Cell) -> @location(0) vec4f {
    let c = textureLoad(tex, vec2u(p.slot, 0u), 0);
    let a = clamp(d.params.x + 0.5 - length(p.offset), 0.0, 1.0) * c.a * d.color.a;
    return vec4f(c.rgb * d.color.rgb * a, a);
}
