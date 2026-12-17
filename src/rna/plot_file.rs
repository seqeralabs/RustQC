//! Writing plots to PNG and SVG files.
//!
//! plotters' file backends write with `std::fs`, which the browser build does
//! not have, so there each plot is drawn in memory and written through
//! [`crate::fs`].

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
    #[cfg(not(target_family = "wasm"))]
    {
        let root = TextBackend::new(BitMapBackend::new(path, size)).into_drawing_area();
        draw(&root)?;
        root.present()?;
        Ok(())
    }
    #[cfg(target_family = "wasm")]
    {
        let mut rgb = vec![0u8; size.0 as usize * size.1 as usize * 3];
        {
            let root =
                TextBackend::new(BitMapBackend::with_buffer(&mut rgb, size)).into_drawing_area();
            draw(&root)?;
            root.present()?;
        }
        let mut png_bytes = Vec::new();
        let mut encoder = png::Encoder::new(&mut png_bytes, size.0, size.1);
        encoder.set_color(png::ColorType::Rgb);
        encoder.set_depth(png::BitDepth::Eight);
        encoder.write_header()?.write_image_data(&rgb)?;
        crate::fs::write(path, png_bytes)?;
        Ok(())
    }
}

/// Draw an SVG of `size` pixels with `draw` and write it to `path`.
pub(crate) fn write_svg(
    path: &Path,
    size: (u32, u32),
    draw: impl FnOnce(&SvgArea<'_>) -> Result<()>,
) -> Result<()> {
    #[cfg(not(target_family = "wasm"))]
    {
        let root = SVGBackend::new(path, size).into_drawing_area();
        draw(&root)?;
        root.present()?;
        Ok(())
    }
    #[cfg(target_family = "wasm")]
    {
        let mut svg = String::new();
        {
            let root = SVGBackend::with_string(&mut svg, size).into_drawing_area();
            draw(&root)?;
            root.present()?;
        }
        crate::fs::write(path, svg)?;
        Ok(())
    }
}
