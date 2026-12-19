//! GPU 资源与绘制。瓦片在工作线程里直接上传，界面线程只提交绘制命令。

use std::num::NonZeroU64;
use std::sync::{Arc, OnceLock};

use eframe::egui_wgpu::{self, wgpu};
use isov_core::Bin;
use wgpu::util::DeviceExt;

/// 动态 uniform 偏移的对齐要求，所有平台都满足 256。
const STRIDE: u64 = 256;

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
pub struct Uniform {
    pub origin: [f32; 2],
    pub basis_x: [f32; 2],
    pub basis_y: [f32; 2],
    pub canvas: [f32; 2],
    pub color: [f32; 4],
    pub uv: [f32; 4],
    pub params: [f32; 4],
}

#[derive(Clone)]
pub enum Shape {
    Points(wgpu::Buffer, u32),
    Image(wgpu::BindGroup),
    Lines(wgpu::Buffer, u32),
    /// 按色表填色的三角形。
    Fill(wgpu::Buffer, u32),
    /// 按色表填色的圆点，每个细胞一个。
    Dots(wgpu::Buffer, u32),
}

/// 细胞填色的顶点：位置，以及在色表里的位置。
#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
pub struct CellVertex {
    pub at: [f32; 2],
    pub slot: u32,
}

pub struct Command {
    pub shape: Shape,
    pub uniform: Uniform,
    /// 填色用的 256 色表。
    pub lut: Option<wgpu::BindGroup>,
}

pub struct Gpu {
    device: wgpu::Device,
    queue: wgpu::Queue,
    points: wgpu::RenderPipeline,
    images: wgpu::RenderPipeline,
    lines: wgpu::RenderPipeline,
    fill: wgpu::RenderPipeline,
    dots: wgpu::RenderPipeline,
    uniform_layout: wgpu::BindGroupLayout,
    texture_layout: wgpu::BindGroupLayout,
    sampler: wgpu::Sampler,
    white: OnceLock<wgpu::BindGroup>,
    review: [OnceLock<wgpu::BindGroup>; 2],
}

impl Gpu {
    pub fn new(rs: &egui_wgpu::RenderState) -> Self {
        let device = rs.device.clone();
        let shader = device.create_shader_module(wgpu::include_wgsl!("draw.wgsl"));
        let uniform_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("uniform"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX_FRAGMENT,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Uniform,
                    has_dynamic_offset: true,
                    min_binding_size: NonZeroU64::new(size_of::<Uniform>() as u64),
                },
                count: None,
            }],
        });
        let texture_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("texture"),
            entries: &[
                wgpu::BindGroupLayoutEntry {
                    binding: 0,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Texture {
                        sample_type: wgpu::TextureSampleType::Float { filterable: true },
                        view_dimension: wgpu::TextureViewDimension::D2,
                        multisampled: false,
                    },
                    count: None,
                },
                wgpu::BindGroupLayoutEntry {
                    binding: 1,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering),
                    count: None,
                },
            ],
        });
        let pipeline = |name: &str, stride: u64, attributes: &[wgpu::VertexAttribute], textured: bool| {
            let mut groups = vec![Some(&uniform_layout)];
            if textured {
                groups.push(Some(&texture_layout));
            }
            let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
                label: Some(name),
                bind_group_layouts: &groups,
                immediate_size: 0,
            });
            // 多边形按三角形逐顶点给出，其余图元是每个实例一个四边形。
            let (step_mode, topology) = match name {
                "fill" => (wgpu::VertexStepMode::Vertex, wgpu::PrimitiveTopology::TriangleList),
                _ => (wgpu::VertexStepMode::Instance, wgpu::PrimitiveTopology::TriangleStrip),
            };
            let instance = wgpu::VertexBufferLayout { array_stride: stride, step_mode, attributes };
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(name),
                layout: Some(&layout),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some(&format!("{name}_vs")),
                    compilation_options: Default::default(),
                    buffers: if stride > 0 { std::slice::from_ref(&instance) } else { &[] },
                },
                primitive: wgpu::PrimitiveState { topology, ..Default::default() },
                depth_stencil: None,
                multisample: Default::default(),
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some(&format!("{name}_fs")),
                    compilation_options: Default::default(),
                    targets: &[Some(wgpu::ColorTargetState {
                        format: rs.target_format,
                        blend: Some(wgpu::BlendState::PREMULTIPLIED_ALPHA_BLENDING),
                        write_mask: wgpu::ColorWrites::ALL,
                    })],
                }),
                multiview_mask: None,
                cache: None,
            })
        };
        // Bin { x: u16, y: u16, count: u32 }
        let points = pipeline("point", 8, &wgpu::vertex_attr_array![0 => Uint16x2, 1 => Uint32], false);
        let lines = pipeline("line", 16, &wgpu::vertex_attr_array![0 => Float32x2, 1 => Float32x2], false);
        let images = pipeline("image", 0, &[], true);
        let cell = wgpu::vertex_attr_array![0 => Float32x2, 1 => Uint32];
        let (fill, dots) = (pipeline("fill", 12, &cell, true), pipeline("dot", 12, &cell, true));
        let sampler = device.create_sampler(&wgpu::SamplerDescriptor {
            mag_filter: wgpu::FilterMode::Linear,
            min_filter: wgpu::FilterMode::Linear,
            ..Default::default()
        });
        Self {
            sampler,
            white: OnceLock::new(),
            review: Default::default(),
            queue: rs.queue.clone(),
            points,
            images,
            lines,
            fill,
            dots,
            uniform_layout,
            texture_layout,
            device,
        }
    }

    fn vertices(&self, bytes: &[u8]) -> wgpu::Buffer {
        self.device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: None,
            contents: bytes,
            usage: wgpu::BufferUsages::VERTEX,
        })
    }

    pub fn upload_bins(&self, bins: &[Bin]) -> Shape {
        // SAFETY: `Bin` 是 repr(C) 的 { u16, u16, u32 }，共 8 字节，没有填充。
        let bytes = unsafe { std::slice::from_raw_parts(bins.as_ptr().cast::<u8>(), size_of_val(bins)) };
        Shape::Points(self.vertices(bytes), bins.len() as u32)
    }

    pub fn upload_segments(&self, segments: &[[f32; 4]]) -> Shape {
        Shape::Lines(self.vertices(bytemuck::cast_slice(segments)), segments.len() as u32)
    }

    pub fn upload_fill(&self, vertices: &[CellVertex]) -> Shape {
        Shape::Fill(self.vertices(bytemuck::cast_slice(vertices)), vertices.len() as u32)
    }

    pub fn upload_dots(&self, cells: &[CellVertex]) -> Shape {
        Shape::Dots(self.vertices(bytemuck::cast_slice(cells)), cells.len() as u32)
    }

    pub fn upload_lut(&self, colors: &[[u8; 4]; 256]) -> wgpu::BindGroup {
        self.texture(256, 1, 4, colors.as_flattened())
    }

    /// 全白的色表。细胞填成同一个颜色时用，颜色由 uniform 给出。
    pub fn white(&self) -> wgpu::BindGroup {
        self.white.get_or_init(|| self.upload_lut(&[[255; 4]; 256])).clone()
    }

    pub fn review_lut(&self, quality: bool) -> &wgpu::BindGroup {
        self.review[quality as usize].get_or_init(|| self.upload_lut(&crate::review::palette(quality)))
    }

    /// `channels` 为 1 或 4。
    pub fn upload_texture(&self, width: u32, height: u32, channels: u32, data: &[u8]) -> Shape {
        Shape::Image(self.texture(width, height, channels, data))
    }

    fn texture(&self, width: u32, height: u32, channels: u32, data: &[u8]) -> wgpu::BindGroup {
        let size = wgpu::Extent3d { width, height, depth_or_array_layers: 1 };
        let texture = self.device.create_texture_with_data(
            &self.queue,
            &wgpu::TextureDescriptor {
                label: None,
                size,
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format: if channels == 1 { wgpu::TextureFormat::R8Unorm } else { wgpu::TextureFormat::Rgba8Unorm },
                usage: wgpu::TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            },
            wgpu::util::TextureDataOrder::LayerMajor,
            data,
        );
        let view = texture.create_view(&Default::default());
        self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &self.texture_layout,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::TextureView(&view) },
                wgpu::BindGroupEntry {
                    binding: 1,
                    resource: wgpu::BindingResource::Sampler(&self.sampler),
                },
            ],
        })
    }

    /// 把一帧的绘制命令打包成 egui 回调。
    pub fn frame(self: &Arc<Self>, commands: Vec<Command>) -> Option<Frame> {
        if commands.is_empty() {
            return None;
        }
        let mut bytes = vec![0u8; commands.len() * STRIDE as usize];
        for (slot, c) in bytes.chunks_mut(STRIDE as usize).zip(&commands) {
            slot[..size_of::<Uniform>()].copy_from_slice(bytemuck::bytes_of(&c.uniform));
        }
        let buffer = self.device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("draws"),
            contents: &bytes,
            usage: wgpu::BufferUsages::UNIFORM,
        });
        let uniforms = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("draws"),
            layout: &self.uniform_layout,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding {
                    buffer: &buffer,
                    offset: 0,
                    size: NonZeroU64::new(size_of::<Uniform>() as u64),
                }),
            }],
        });
        Some(Frame { gpu: self.clone(), uniforms, commands })
    }
}

pub struct Frame {
    gpu: Arc<Gpu>,
    uniforms: wgpu::BindGroup,
    commands: Vec<Command>,
}

impl egui_wgpu::CallbackTrait for Frame {
    fn paint(
        &self,
        info: eframe::egui::PaintCallbackInfo,
        pass: &mut wgpu::RenderPass<'static>,
        _: &egui_wgpu::CallbackResources,
    ) {
        // 裁剪区域和视口在调用前已由 egui 设好。
        if info.clip_rect_in_pixels().width_px <= 0 || info.clip_rect_in_pixels().height_px <= 0 {
            return;
        }
        for (i, c) in self.commands.iter().enumerate() {
            let gpu = &self.gpu;
            let (pipeline, buffer, texture, vertices, instances) = match &c.shape {
                Shape::Points(b, n) => (&gpu.points, Some(b), None, 4, *n),
                Shape::Lines(b, n) => (&gpu.lines, Some(b), None, 4, *n),
                Shape::Image(g) => (&gpu.images, None, Some(g), 4, 1),
                Shape::Fill(b, n) => (&gpu.fill, Some(b), c.lut.as_ref(), *n, 1),
                Shape::Dots(b, n) => (&gpu.dots, Some(b), c.lut.as_ref(), 4, *n),
            };
            pass.set_pipeline(pipeline);
            pass.set_bind_group(0, &self.uniforms, &[i as u32 * STRIDE as u32]);
            if let Some(b) = buffer {
                pass.set_vertex_buffer(0, b.slice(..));
            }
            if let Some(g) = texture {
                pass.set_bind_group(1, g, &[]);
            }
            pass.draw(0..vertices, 0..instances);
        }
    }
}
