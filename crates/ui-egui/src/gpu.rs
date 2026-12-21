//! The GPU viewport in the window: an `egui_wgpu` paint callback drawing through
//! [`fieldcraft_gpu::view`]'s pipelines, offscreen at the scene's samples and depth before the
//! window's pass ([`Offscreen`]), which then lays the picture in at one sample with no depth.
//! Geometry is uploaded when the scene changes; each frame only the camera uniform changes. The
//! picture is drawn again only when a layer or the camera changed: a frame the rest of the window
//! asks for (a job's progress) lays in the last one. The setup's symbols are a second scene,
//! uploaded on their own, so zooming (which resizes them) never uploads the mesh again; the
//! selection highlight is a third, small scene (the overlay), so a hover change uploads only the
//! overlay. Device errors (out of memory, validation) go to [`GpuErrors`] and the status bar
//! instead of wgpu's default handler, which panics.
//!
//! Adapted from SolidCraft's `crates/ui-egui/src/gpu.rs` (MIT OR Apache-2.0), see
//! ATTRIBUTION.md.

use std::sync::{Arc, Mutex};

use egui_wgpu::wgpu;
pub use fieldcraft_gpu::view::{Frame, GpuErrors, GpuScene, GpuTarget, LineWidths};
use fieldcraft_gpu::view::{Layer, Offscreen, Pipelines};

/// Longest device error message kept for the status bar.
const MAX_ERROR_LEN: usize = 500;

/// Where the UI hands a new scene to the renderer (taken on the next frame's `prepare`).
pub type SceneSlot = Arc<Mutex<Option<GpuScene>>>;

/// Per-frame parameters.
pub struct ViewportCallback {
    /// Changes whenever the scene does; the slot holds the scene for a new key.
    pub key: u64,
    pub slot: SceneSlot,
    /// The same for the setup's symbols.
    pub symbols_key: u64,
    pub symbols_slot: SceneSlot,
    /// The same for the overlay (the selection highlight).
    pub overlay_key: u64,
    pub overlay_slot: SceneSlot,
    pub frame: Frame,
}

/// An uploaded layer and the key it was uploaded for.
#[derive(Default)]
struct Keyed {
    key: Option<u64>,
    layer: Layer,
}

impl Keyed {
    /// Upload the scene for `key` when it is new: whether the layer changed.
    fn take(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, key: u64, slot: &SceneSlot) -> bool {
        if self.key == Some(key) {
            return false;
        }
        let Some(sc) = slot.lock().ok().and_then(|mut s| s.take()) else { return false };
        self.layer.upload(device, queue, &sc);
        self.key = Some(key);
        true
    }
}

struct Resources {
    pipelines: Pipelines,
    offscreen: Offscreen,
    scene: Keyed,
    symbols: Keyed,
    overlay: Keyed,
    /// The camera the offscreen picture was last drawn with; `None` until one is drawn.
    drawn: Option<Frame>,
    /// How many pictures were drawn.
    #[cfg(test)]
    pictures: usize,
}

/// Create the pipelines. Call once with the app's render state and the scene's depth and MSAA
/// settings; the window's own pass (egui's) draws at one sample with no depth.
/// Device errors are logged and kept in `errors` for the status bar (`ctx` is repainted so it
/// shows), replacing wgpu's default handler, which panics.
pub fn install(rs: &egui_wgpu::RenderState, depth_bits: u8, samples: u32, errors: GpuErrors, ctx: egui::Context) -> GpuTarget {
    rs.device.on_uncaptured_error(Arc::new(move |e: wgpu::Error| {
        let text: String = e.to_string().chars().take(MAX_ERROR_LEN).collect();
        log::error!("graphics device error: {text}");
        if let Ok(mut slot) = errors.lock() {
            *slot = Some(text);
        }
        ctx.request_repaint();
    }));
    let scene = GpuTarget { format: rs.target_format, depth: egui_wgpu::depth_format_from_bits(depth_bits, 0), samples };
    let window = GpuTarget { format: rs.target_format, depth: None, samples: 1 };
    rs.renderer.write().callback_resources.insert(Resources::new(&rs.device, scene, window));
    scene
}

impl Resources {
    /// For a scene drawn to target `scene`, shown in a window pass of target `window`.
    fn new(device: &wgpu::Device, scene: GpuTarget, window: GpuTarget) -> Self {
        Resources {
            pipelines: Pipelines::new(device, scene),
            offscreen: Offscreen::new(device, scene, window),
            scene: Keyed::default(),
            symbols: Keyed::default(),
            overlay: Keyed::default(),
            drawn: None,
            #[cfg(test)]
            pictures: 0,
        }
    }
}

impl egui_wgpu::CallbackTrait for ViewportCallback {
    fn prepare(
        &self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        _screen: &egui_wgpu::ScreenDescriptor,
        encoder: &mut wgpu::CommandEncoder,
        resources: &mut egui_wgpu::CallbackResources,
    ) -> Vec<wgpu::CommandBuffer> {
        let Some(res) = resources.get_mut::<Resources>() else { return Vec::new() };
        let scene = res.scene.take(device, queue, self.key, &self.slot);
        let symbols = res.symbols.take(device, queue, self.symbols_key, &self.symbols_slot);
        let overlay = res.overlay.take(device, queue, self.overlay_key, &self.overlay_slot);
        // The picture is the layers seen from the frame (its camera and size): the same ones
        // draw the same picture.
        if !(scene || symbols || overlay) && res.drawn == Some(self.frame) {
            return Vec::new();
        }
        res.drawn = Some(self.frame);
        #[cfg(test)]
        {
            res.pictures += 1;
        }
        res.pipelines.write_frame(queue, &self.frame);
        // The picture at the viewport's size in pixels, drawn before the window's pass.
        let size = [self.frame.size_px[0].round().max(1.0) as u32, self.frame.size_px[1].round().max(1.0) as u32];
        let Resources { pipelines, offscreen, scene, symbols, overlay, .. } = res;
        offscreen.draw(device, encoder, size, |pass| pipelines.paint(pass, &scene.layer, &symbols.layer, &overlay.layer));
        Vec::new()
    }

    fn paint(&self, info: egui::PaintCallbackInfo, pass: &mut wgpu::RenderPass<'static>, resources: &egui_wgpu::CallbackResources) {
        let Some(res) = resources.get::<Resources>() else { return };
        let vp = info.viewport_in_pixels();
        if vp.width_px <= 0 || vp.height_px <= 0 {
            return;
        }
        pass.set_viewport(vp.left_px as f32, vp.top_px as f32, vp.width_px as f32, vp.height_px as f32, 0.0, 1.0);
        res.offscreen.blit(pass);
    }
}

#[cfg(test)]
mod tests {
    use egui_wgpu::CallbackTrait;
    use fieldcraft_engine::view::{self, Palette};
    use fieldcraft_gpu::capture::{self, Capturer};
    use fieldcraft_gpu::select::{self, Policy};
    use fieldcraft_render::{Orientation, StandardView};

    use super::*;

    /// The window draws what a headless capture draws, byte for byte: the sample model, its
    /// symbols and an overlay go through the window's paint callback (slots, `prepare` drawing
    /// the picture offscreen at the capture's samples and depth, `paint` laying it into the
    /// capture's pass with the viewport set), and the pixels equal [`Capturer::rgba`]'s. This pins
    /// the pipelines and the offscreen route the window and the captures share; a frame that
    /// changes neither draws no new picture.
    #[test]
    fn the_window_draws_what_a_capture_draws() {
        let _turn = crate::gpu_turn();
        let cap = match Capturer::open(Policy::from_env().unwrap()) {
            Ok(Some(c)) => c,
            Ok(None) if select::gpu_required() => panic!("FIELDCRAFT_REQUIRE_GPU=1 but no GPU adapter"),
            Err(e) if select::gpu_required() => panic!("FIELDCRAFT_REQUIRE_GPU=1 but no GPU device: {e}"),
            Ok(None) => return eprintln!("no GPU adapter: skipped"),
            Err(e) => return eprintln!("no GPU device ({e}): skipped"),
        };
        let mut session = fieldcraft_engine::Session::default();
        session.execute("file.sample", &serde_json::json!({"name": "cantilever"})).unwrap();
        let (w, h) = (240u32, 160u32);
        let f = view::frame(&session, &Orientation::of(StandardView::Iso), w as usize, h as usize, &Palette::LIGHT, None);
        // The overlay: the first few faces again, as a selection highlight repeats them.
        let overlay = fieldcraft_render::Scene { tris: f.scene.tris.iter().take(40).cloned().collect(), ..Default::default() };
        assert!(!f.scene.tris.is_empty() && !overlay.tris.is_empty());

        let (device, queue, target) = cap.device();
        let mut resources = egui_wgpu::CallbackResources::default();
        resources.insert(Resources::new(device, target, target));
        let slot = |s: &fieldcraft_render::Scene| -> SceneSlot { Arc::new(Mutex::new(Some(GpuScene::from_scene(s, 1.0, LineWidths::Points)))) };
        let cb = ViewportCallback {
            key: 1,
            slot: slot(&f.scene),
            symbols_key: 1,
            symbols_slot: slot(&f.symbols),
            overlay_key: 1,
            overlay_slot: slot(&overlay),
            frame: Frame::of(&f.cam, w as f32, h as f32, f.scene.radius),
        };
        let mut encoder = device.create_command_encoder(&Default::default());
        let screen = egui_wgpu::ScreenDescriptor { size_in_pixels: [w, h], pixels_per_point: 1.0 };
        assert!(cb.prepare(device, queue, &screen, &mut encoder, &mut resources).is_empty());
        // What `prepare` recorded (the picture drawn offscreen) runs before the window's pass, as
        // egui-wgpu submits it ahead of its render pass.
        queue.submit([encoder.finish()]);
        let rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(w as f32, h as f32));
        let info = || egui::PaintCallbackInfo { viewport: rect, clip_rect: rect, pixels_per_point: 1.0, screen_size_px: [w, h] };
        let drawn = cap.offscreen(w, h, |pass| cb.paint(info(), pass, &resources)).unwrap();
        let window = capture::finish(&drawn, &f.scene, &[&f.symbols, &overlay], &f.cam, w, h).unwrap();

        let headless = cap.rgba(&f.scene, &[&f.symbols, &overlay], &f.cam, w, h).unwrap();
        assert_eq!(window.len(), (w * h * 4) as usize);
        assert!(window == headless, "the window's pixels differ from the capture's");
        // And the picture has the model in it, not only the background.
        let distinct: std::collections::HashSet<&[u8]> = window.chunks(4).collect();
        assert!(distinct.len() > 50, "{} colours", distinct.len());

        // A frame with the same layers and camera draws no picture and lays in the last one.
        let mut encoder = device.create_command_encoder(&Default::default());
        assert!(cb.prepare(device, queue, &screen, &mut encoder, &mut resources).is_empty());
        queue.submit([encoder.finish()]);
        let again = cap.offscreen(w, h, |pass| cb.paint(info(), pass, &resources)).unwrap();
        assert!(capture::finish(&again, &f.scene, &[&f.symbols, &overlay], &f.cam, w, h).unwrap() == window);
        assert_eq!(resources.get::<Resources>().map(|r| r.pictures), Some(1));
        // Another camera draws one.
        let turned = ViewportCallback { frame: Frame { back: [0.0, 0.0, 1.0], ..cb.frame }, ..cb };
        let mut encoder = device.create_command_encoder(&Default::default());
        assert!(turned.prepare(device, queue, &screen, &mut encoder, &mut resources).is_empty());
        queue.submit([encoder.finish()]);
        assert_eq!(resources.get::<Resources>().map(|r| r.pictures), Some(2));
    }
}
