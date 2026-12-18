//! Support for the browser builds (Emscripten, see `web/`).
//!
//! Both builds are ordinary Emscripten programs: `main()` runs through
//! `callMain`, files live in Emscripten's filesystem, and stdout/stderr go to
//! the module's `print`/`printErr`. This module only holds what Emscripten
//! does not cover:
//!
//! - [`progress_target`]: where the progress bar draws, since the page has a
//!   status line rather than a terminal.
//! - A per-thread cache in front of Emscripten's malloc, in the threaded build.

use std::io;
use std::sync::atomic::{AtomicBool, Ordering};

use indicatif::{ProgressDrawTarget, TermLike};

/// Escape sequence that marks a progress line for the docs page's worker
/// (`docs/public/run/worker.js`), which shows it as the status line.
const PROGRESS_PREFIX: &str = "\x1b]rustqc;progress;";

/// Draw target for the progress bar: the page's status line when the worker
/// asks for it by setting `RUSTQC_PROGRESS`, otherwise none, so that Node,
/// biowasm and sandbox.bio, which show a plain log, get no redraws.
pub fn progress_target() -> ProgressDrawTarget {
    if std::env::var_os("RUSTQC_PROGRESS").is_some() {
        ProgressDrawTarget::term_like_with_hz(Box::new(StatusLine::default()), 4)
    } else {
        ProgressDrawTarget::hidden()
    }
}

/// Sends each drawn progress line, without colours, as one marked stderr
/// line, and an empty one when the bar is cleared.
#[derive(Debug, Default)]
struct StatusLine {
    /// Set by `clear_line`, unset by a write: still set at `flush` means the
    /// bar was cleared rather than redrawn.
    cleared: AtomicBool,
}

impl StatusLine {
    fn send(&self, line: &str) {
        eprintln!("{PROGRESS_PREFIX}{line}\x07");
    }
}

impl TermLike for StatusLine {
    fn width(&self) -> u16 {
        100
    }
    fn move_cursor_up(&self, _n: usize) -> io::Result<()> {
        Ok(())
    }
    fn move_cursor_down(&self, _n: usize) -> io::Result<()> {
        Ok(())
    }
    fn move_cursor_right(&self, _n: usize) -> io::Result<()> {
        Ok(())
    }
    fn move_cursor_left(&self, _n: usize) -> io::Result<()> {
        Ok(())
    }
    fn write_line(&self, s: &str) -> io::Result<()> {
        self.write_str(s)
    }
    fn write_str(&self, s: &str) -> io::Result<()> {
        let line = console::strip_ansi_codes(s);
        let line = line.trim();
        if !line.is_empty() {
            self.cleared.store(false, Ordering::Relaxed);
            self.send(line);
        }
        Ok(())
    }
    fn clear_line(&self) -> io::Result<()> {
        self.cleared.store(true, Ordering::Relaxed);
        Ok(())
    }
    fn flush(&self) -> io::Result<()> {
        if self.cleared.swap(false, Ordering::Relaxed) {
            self.send("");
        }
        Ok(())
    }
}

#[cfg(target_feature = "atomics")]
mod alloc {
    //! Per-thread free lists for small blocks in front of Emscripten's malloc.
    //!
    //! Emscripten's dlmalloc takes one global lock, so with many threads they
    //! mostly wait for each other (a GM12878 run with every tool, 8 threads:
    //! over 16 minutes against 2 natively). mimalloc avoids the lock but uses
    //! more memory and hit the 16 GiB cap on the same run.
    //!
    //! Blocks of up to [`MAX_CACHED`] bytes are rounded up to a power of two and
    //! recycled by the freeing thread, whichever thread allocated them; only
    //! cache misses and overflow reach malloc.

    use std::alloc::{GlobalAlloc, Layout, System};

    #[global_allocator]
    static ALLOC: ThreadCache = ThreadCache;

    struct ThreadCache;

    const MIN_SHIFT: u32 = 4;
    const MAX_SHIFT: u32 = 16;
    const MAX_CACHED: usize = 1 << MAX_SHIFT;
    const CLASSES: usize = (MAX_SHIFT - MIN_SHIFT + 1) as usize;
    /// Bytes each thread keeps per size class before returning blocks to malloc.
    const CACHE_BYTES: usize = 1 << 20;
    /// Cached blocks share one alignment, so malloc can hand them back for any class.
    const CACHE_ALIGN: usize = 16;

    struct FreeLists {
        head: [*mut u8; CLASSES],
        len: [usize; CLASSES],
    }

    thread_local! {
        static FREE: std::cell::UnsafeCell<FreeLists> = const {
            std::cell::UnsafeCell::new(FreeLists {
                head: [std::ptr::null_mut(); CLASSES],
                len: [0; CLASSES],
            })
        };
    }

    /// The size class for `layout`, or `None` if it bypasses the cache.
    fn class(layout: Layout) -> Option<usize> {
        (layout.size() <= MAX_CACHED && layout.align() <= CACHE_ALIGN).then(|| {
            let shift = layout
                .size()
                .max(1 << MIN_SHIFT)
                .next_power_of_two()
                .trailing_zeros();
            (shift - MIN_SHIFT) as usize
        })
    }

    fn class_layout(class: usize) -> Layout {
        // Sizes are powers of two from 16 to 64 KiB with alignment 16: always valid.
        Layout::from_size_align(1 << (class as u32 + MIN_SHIFT), CACHE_ALIGN)
            .unwrap_or_else(|_| unreachable!())
    }

    unsafe impl GlobalAlloc for ThreadCache {
        unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
            let Some(c) = class(layout) else {
                return System.alloc(layout);
            };
            let cached = FREE.try_with(|f| {
                let f = &mut *f.get();
                let block = f.head[c];
                if !block.is_null() {
                    f.head[c] = *(block as *mut *mut u8);
                    f.len[c] -= 1;
                }
                block
            });
            match cached {
                Ok(block) if !block.is_null() => block,
                _ => System.alloc(class_layout(c)),
            }
        }

        unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
            let Some(c) = class(layout) else {
                return System.dealloc(ptr, layout);
            };
            let kept = FREE.try_with(|f| {
                let f = &mut *f.get();
                if f.len[c] << (c as u32 + MIN_SHIFT) >= CACHE_BYTES {
                    return false;
                }
                *(ptr as *mut *mut u8) = f.head[c];
                f.head[c] = ptr;
                f.len[c] += 1;
                true
            });
            if kept != Ok(true) {
                System.dealloc(ptr, class_layout(c));
            }
        }

        unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
            let new_layout = Layout::from_size_align_unchecked(new_size, layout.align());
            match (class(layout), class(new_layout)) {
                (None, None) => System.realloc(ptr, layout, new_size),
                (Some(a), Some(b)) if a == b => ptr,
                _ => {
                    let new = self.alloc(new_layout);
                    if !new.is_null() {
                        std::ptr::copy_nonoverlapping(ptr, new, layout.size().min(new_size));
                        self.dealloc(ptr, layout);
                    }
                    new
                }
            }
        }
    }
}
