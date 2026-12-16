//! Bundled fonts for plot rendering.
//!
//! plotters is built with its pure-Rust `ab_glyph` text backend, which has no
//! system font lookup. We therefore embed DejaVu Sans (regular and bold) and
//! register it under the `"sans-serif"` family used by every plot, so output
//! no longer depends on fontconfig/freetype or on fonts installed on the host.
//!
//! Note: bold must be requested when the font is constructed, i.e.
//! `("sans-serif", size, FontStyle::Bold).into_font()`. `FontDesc::style(Bold)` keeps the
//! already-loaded regular face with the ab_glyph backend and silently renders regular text.
//!
//! PNG plots must be drawn through [`TextBackend`], which fixes the letter spacing of plotters'
//! ab_glyph text path (see there).
//!
//! DejaVu is distributed under a permissive licence, see `assets/fonts/LICENSE-DejaVu`.

use ab_glyph::{point, Font, FontRef, ScaleFont};
use plotters::style::{register_font, FontStyle};
use plotters_backend::text_anchor::{HPos, VPos};
use plotters_backend::{
    BackendColor, BackendCoord, BackendStyle, BackendTextStyle, DrawingBackend, DrawingErrorKind,
};
use std::sync::{Once, OnceLock};

static DEJAVU_SANS: &[u8] = include_bytes!("../../assets/fonts/DejaVuSans.ttf");
static DEJAVU_SANS_BOLD: &[u8] = include_bytes!("../../assets/fonts/DejaVuSans-Bold.ttf");

static REGISTER: Once = Once::new();

/// Register the bundled fonts with plotters (idempotent, thread-safe).
///
/// Must be called before any text is drawn; every plot render function calls it.
pub(crate) fn ensure_registered() {
    REGISTER.call_once(|| {
        // `InvalidFont` has no `Debug` impl, so `expect` is unavailable.
        assert!(
            register_font("sans-serif", FontStyle::Normal, DEJAVU_SANS).is_ok(),
            "bundled DejaVu Sans is not a valid font"
        );
        assert!(
            register_font("sans-serif", FontStyle::Bold, DEJAVU_SANS_BOLD).is_ok(),
            "bundled DejaVu Sans Bold is not a valid font"
        );
    });
}

/// The bundled face that plotters would use for `family` and `style`, if it is ours.
///
/// Mirrors plotters' lookup: styles we did not register fall back to the regular face.
fn bundled_face(family: &str, style: FontStyle) -> Option<&'static FontRef<'static>> {
    static REGULAR: OnceLock<FontRef<'static>> = OnceLock::new();
    static BOLD: OnceLock<FontRef<'static>> = OnceLock::new();
    if family != "sans-serif" {
        return None;
    }
    let (cell, bytes) = match style {
        FontStyle::Bold => (&BOLD, DEJAVU_SANS_BOLD),
        _ => (&REGULAR, DEJAVU_SANS),
    };
    Some(cell.get_or_init(|| {
        FontRef::try_from_slice(bytes).unwrap_or_else(|_| panic!("bundled DejaVu Sans is invalid"))
    }))
}

/// A bitmap backend wrapper that draws text with correct letter spacing.
///
/// plotters 0.3.7 draws each ab_glyph glyph at the pen position but ignores the
/// glyph's left side bearing (`px_bounds().min.x`), so letters with a small or
/// negative bearing (`j`, `J`, `t`, `y`, ...) are drawn a pixel or two off and
/// words get visible gaps. This wrapper draws text itself, the same way plotters
/// does (same size, vertical position, kerning and anchoring), but places every
/// glyph at its true position. All other drawing is passed through unchanged.
///
/// Text in other font families is left to the wrapped backend.
pub(crate) struct TextBackend<B> {
    inner: B,
}

impl<B: DrawingBackend> TextBackend<B> {
    pub(crate) fn new(inner: B) -> Self {
        Self { inner }
    }
}

impl<B: DrawingBackend> DrawingBackend for TextBackend<B> {
    type ErrorType = B::ErrorType;

    fn get_size(&self) -> (u32, u32) {
        self.inner.get_size()
    }

    fn ensure_prepared(&mut self) -> Result<(), DrawingErrorKind<Self::ErrorType>> {
        self.inner.ensure_prepared()
    }

    fn present(&mut self) -> Result<(), DrawingErrorKind<Self::ErrorType>> {
        self.inner.present()
    }

    fn draw_pixel(
        &mut self,
        point: BackendCoord,
        color: BackendColor,
    ) -> Result<(), DrawingErrorKind<Self::ErrorType>> {
        self.inner.draw_pixel(point, color)
    }

    fn draw_line<S: BackendStyle>(
        &mut self,
        from: BackendCoord,
        to: BackendCoord,
        style: &S,
    ) -> Result<(), DrawingErrorKind<Self::ErrorType>> {
        self.inner.draw_line(from, to, style)
    }

    fn draw_rect<S: BackendStyle>(
        &mut self,
        upper_left: BackendCoord,
        bottom_right: BackendCoord,
        style: &S,
        fill: bool,
    ) -> Result<(), DrawingErrorKind<Self::ErrorType>> {
        self.inner.draw_rect(upper_left, bottom_right, style, fill)
    }

    fn draw_path<S: BackendStyle, I: IntoIterator<Item = BackendCoord>>(
        &mut self,
        path: I,
        style: &S,
    ) -> Result<(), DrawingErrorKind<Self::ErrorType>> {
        self.inner.draw_path(path, style)
    }

    fn draw_circle<S: BackendStyle>(
        &mut self,
        center: BackendCoord,
        radius: u32,
        style: &S,
        fill: bool,
    ) -> Result<(), DrawingErrorKind<Self::ErrorType>> {
        self.inner.draw_circle(center, radius, style, fill)
    }

    fn fill_polygon<S: BackendStyle, I: IntoIterator<Item = BackendCoord>>(
        &mut self,
        vert: I,
        style: &S,
    ) -> Result<(), DrawingErrorKind<Self::ErrorType>> {
        self.inner.fill_polygon(vert, style)
    }

    fn estimate_text_size<S: BackendTextStyle>(
        &self,
        text: &str,
        style: &S,
    ) -> Result<(u32, u32), DrawingErrorKind<Self::ErrorType>> {
        self.inner.estimate_text_size(text, style)
    }

    fn blit_bitmap(
        &mut self,
        pos: BackendCoord,
        size: (u32, u32),
        src: &[u8],
    ) -> Result<(), DrawingErrorKind<Self::ErrorType>> {
        self.inner.blit_bitmap(pos, size, src)
    }

    fn draw_text<S: BackendTextStyle>(
        &mut self,
        text: &str,
        style: &S,
        pos: BackendCoord,
    ) -> Result<(), DrawingErrorKind<Self::ErrorType>> {
        let Some(face) = bundled_face(style.family().as_str(), style.style()) else {
            return self.inner.draw_text(text, style, pos);
        };
        let color = style.color();
        if color.alpha == 0.0 {
            return Ok(());
        }

        // Anchoring, as in plotters-backend's default `draw_text`.
        let ((min_x, min_y), (max_x, max_y)) = style
            .layout_box(text)
            .map_err(|e| DrawingErrorKind::FontError(Box::new(e)))?;
        let (width, height) = (max_x - min_x, max_y - min_y);
        let dx = match style.anchor().h_pos {
            HPos::Left => 0,
            HPos::Right => -width,
            HPos::Center => -width / 2,
        };
        let dy = match style.anchor().v_pos {
            VPos::Top => 0,
            VPos::Center => -height / 2,
            VPos::Bottom => -height,
        };
        let trans = style.transform();
        let (w, h) = self.get_size();

        // Glyph layout, as in plotters' ab_glyph `FontData::draw`, plus the
        // side bearing it leaves out.
        let size = style.size() as f32;
        let font = face.as_scaled(size);
        let mut pen = 0f32;
        let mut prev = None;
        for c in text.chars() {
            let id = font.glyph_id(c);
            if let Some(prev) = prev {
                pen += font.kern(prev, id);
            }
            prev = Some(id);
            let mut glyph = font.scaled_glyph(c);
            glyph.position = point(pen, 0.0);
            if let Some(outline) = font.outline_glyph(glyph) {
                let bounds = outline.px_bounds();
                let x0 = bounds.min.x as i32;
                let y0 = (size / 2.0 + bounds.min.y) as i32;
                let mut result = Ok(());
                outline.draw(|gx, gy, coverage| {
                    if result.is_err() {
                        return;
                    }
                    let (x, y) =
                        trans.transform(x0 + gx as i32 + dx - min_x, y0 + gy as i32 + dy - min_y);
                    let (x, y) = (pos.0 + x, pos.1 + y);
                    if x >= 0 && x < w as i32 && y >= 0 && y < h as i32 {
                        result = self.inner.draw_pixel((x, y), color.mix(coverage as f64));
                    }
                });
                result?;
            }
            pen += font.h_advance(id);
        }
        Ok(())
    }
}
