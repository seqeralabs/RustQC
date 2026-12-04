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
//! DejaVu is distributed under a permissive licence, see `assets/fonts/LICENSE-DejaVu`.

use plotters::style::{register_font, FontStyle};
use std::sync::Once;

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
