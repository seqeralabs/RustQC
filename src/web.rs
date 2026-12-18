//! Support for the browser builds (Emscripten, see `web/`).
//!
//! Both builds are ordinary Emscripten programs: `main()` runs through
//! `callMain`, files live in Emscripten's filesystem, and stdout/stderr go to
//! the module's `print`/`printErr`. This module only holds what Emscripten
//! does not cover:
//!
//! - [`console`] and [`indicatif`] stand-ins. Both crates assume a terminal and
//!   indicatif's spinner ticks from its own thread, which the single-threaded
//!   build cannot start.
//! - A per-thread cache in front of Emscripten's malloc, in the threaded build.

/// Escape sequence that marks a progress line for the docs page's worker
/// (`docs/public/run/worker.js`), which shows it as the status line. Only sent
/// when the `RUSTQC_PROGRESS` environment variable is set, so a plain terminal
/// (Node, biowasm, sandbox.bio) never sees it.
const PROGRESS_PREFIX: &str = "\x1b]rustqc;progress;";

fn progress(msg: &str) {
    use std::sync::OnceLock;
    static ENABLED: OnceLock<bool> = OnceLock::new();
    if *ENABLED.get_or_init(|| std::env::var_os("RUSTQC_PROGRESS").is_some()) {
        eprintln!("{PROGRESS_PREFIX}{msg}\x07");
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

/// Plain-text stand-in for the `console` crate.
pub mod console {
    use std::borrow::Cow;

    /// Text style, written as ANSI SGR codes, which the page turns into colours.
    #[derive(Debug, Clone, Default)]
    pub struct Style(Vec<&'static str>);

    impl Style {
        pub fn new() -> Self {
            Style::default()
        }
        fn with(mut self, code: &'static str) -> Self {
            self.0.push(code);
            self
        }
        pub fn bold(self) -> Self {
            self.with("1")
        }
        pub fn dim(self) -> Self {
            self.with("2")
        }
        pub fn red(self) -> Self {
            self.with("31")
        }
        pub fn green(self) -> Self {
            self.with("32")
        }
        pub fn yellow(self) -> Self {
            self.with("33")
        }
        pub fn cyan(self) -> Self {
            self.with("36")
        }
        pub fn apply_to<D>(&self, val: D) -> Styled<D> {
            Styled(self.0.join(";"), val)
        }
    }

    /// A value wrapped in its style's escape codes.
    pub struct Styled<D>(String, D);

    impl<D: std::fmt::Display> std::fmt::Display for Styled<D> {
        fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            if self.0.is_empty() {
                return self.1.fmt(f);
            }
            // Formatting the value with `f` keeps its width and alignment, as console does.
            write!(f, "\x1b[{}m", self.0)?;
            self.1.fmt(f)?;
            f.write_str("\x1b[0m")
        }
    }

    /// The page's output panel.
    pub struct Term;

    impl Term {
        pub fn stderr() -> Self {
            Term
        }
        /// Rows and columns; summary boxes clamp the width to 40..=80.
        pub fn size(&self) -> (u16, u16) {
            (24, 86)
        }
    }

    /// Width in columns, not counting escape codes.
    pub fn measure_text_width(s: &str) -> usize {
        let mut width = 0;
        let mut chars = s.chars();
        while let Some(c) = chars.next() {
            if c == '\x1b' {
                chars.by_ref().find(|&c| c == 'm');
            } else {
                width += 1;
            }
        }
        width
    }

    pub fn truncate_str<'a>(s: &'a str, width: usize, tail: &str) -> Cow<'a, str> {
        if s.chars().count() <= width {
            return Cow::Borrowed(s);
        }
        let keep = width.saturating_sub(tail.chars().count());
        Cow::Owned(s.chars().take(keep).chain(tail.chars()).collect())
    }
}

/// Stand-in for the `indicatif` spinner: messages go to the page's status line.
pub mod indicatif {
    use std::time::Duration;

    #[derive(Debug)]
    pub struct ProgressBar {
        hidden: bool,
    }

    impl ProgressBar {
        pub fn hidden() -> Self {
            ProgressBar { hidden: true }
        }
        pub fn new_spinner() -> Self {
            ProgressBar { hidden: false }
        }
        pub fn set_style(&self, _style: ProgressStyle) {}
        pub fn enable_steady_tick(&self, _interval: Duration) {}
        pub fn set_message(&self, msg: String) {
            if !self.hidden {
                super::progress(&msg);
            }
        }
        pub fn finish_and_clear(&self) {
            self.set_message(String::new());
        }
    }

    pub struct ProgressStyle;

    impl ProgressStyle {
        pub fn with_template(_template: &str) -> Result<Self, std::convert::Infallible> {
            Ok(ProgressStyle)
        }
        pub fn tick_strings(self, _ticks: &[&str]) -> Self {
            self
        }
    }
}
