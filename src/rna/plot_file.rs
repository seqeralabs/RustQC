//! Writing plots to PNG and SVG files.
//!
//! Every build, the browser ones included (Emscripten, wasm64), writes with
//! plotters' own file backends, so the files are the same bytes everywhere.

use std::path::Path;

use anyhow::Result;
use plotters::coord::Shift;
use plotters::prelude::*;

use crate::rna::fonts::TextBackend;

/// Drawing area of a PNG plot.
pub(crate) type PngArea<'a> = DrawingArea<TextBackend<BitMapBackend<'a>>, Shift>;

/// Drawing area of an SVG plot.
pub(crate) type SvgArea<'a> = DrawingArea<SVGBackend<'a>, Shift>;

/// Draw a PNG of `size` pixels with `draw` and write it to `path`.
pub(crate) fn write_png(
    path: &Path,
    size: (u32, u32),
    draw: impl FnOnce(&PngArea<'_>) -> Result<()>,
) -> Result<()> {
    let root = TextBackend::new(BitMapBackend::new(path, size)).into_drawing_area();
    draw(&root)?;
    root.present()?;
    Ok(())
}

/// Draw an SVG of `size` pixels with `draw` and write it to `path`.
pub(crate) fn write_svg(
    path: &Path,
    size: (u32, u32),
    draw: impl FnOnce(&SvgArea<'_>) -> Result<()>,
) -> Result<()> {
    let root = SVGBackend::new(path, size).into_drawing_area();
    draw(&root)?;
    root.present()?;
    Ok(())
}
