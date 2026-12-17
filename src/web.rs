//! Browser entry point (wasm64 build only, see `web/`).
//!
//! The page runs each analysis in a fresh Web Worker: it calls
//! `initThreadPool`, registers the user's files with [`register_input`], calls
//! [`run`] with the same arguments as `rustqc rna`, then collects the written
//! files with [`take_outputs`]. Terminal output and log lines are posted to a
//! `BroadcastChannel`, which every rayon thread can reach.

use std::cell::RefCell;
use std::sync::OnceLock;

use js_sys::{Array, Uint8Array};
use wasm_bindgen::prelude::*;
use web_sys::BroadcastChannel;

// Links in wasm-bindgen-rayon, which exports `initThreadPool` to the page.
use wasm_bindgen_rayon as _;

#[global_allocator]
static ALLOC: ThreadCache = ThreadCache;

/// Per-thread free lists for small blocks in front of [`HEAP`].
///
/// Blocks of up to [`MAX_CACHED`] bytes are rounded up to a power of two and
/// recycled by the freeing thread, whichever thread allocated them; only cache
/// misses and overflow take the heap lock.
struct ThreadCache;

/// The shared heap, replacing std's wasm allocator for two reasons: std puts
/// it behind a spin lock, and grows memory a few pages at a time, and every
/// grow of shared memory interrupts all threads. Both made more threads run
/// slower than one.
static HEAP: std::sync::Mutex<dlmalloc::Dlmalloc<BigSteps>> =
    std::sync::Mutex::new(dlmalloc::Dlmalloc::new_with_allocator(BigSteps));

/// Grows wasm memory in steps of at least [`GROW_STEP`].
struct BigSteps;

const PAGE: usize = 64 << 10;
const GROW_STEP: usize = 64 << 20;

unsafe impl dlmalloc::Allocator for BigSteps {
    fn alloc(&self, size: usize) -> (*mut u8, usize, u32) {
        use core::arch::wasm64::memory_grow;
        // Near the memory cap a full step may not fit when the request does.
        for pages in [size.max(GROW_STEP).div_ceil(PAGE), size.div_ceil(PAGE)] {
            let prev = memory_grow(0, pages);
            if prev != usize::MAX {
                return ((prev * PAGE) as *mut u8, pages * PAGE, 0);
            }
        }
        (std::ptr::null_mut(), 0, 0)
    }

    fn remap(&self, _: *mut u8, _: usize, _: usize, _: bool) -> *mut u8 {
        std::ptr::null_mut()
    }

    fn free_part(&self, _: *mut u8, _: usize, _: usize) -> bool {
        false
    }

    fn free(&self, _: *mut u8, _: usize) -> bool {
        false
    }

    fn can_release_part(&self, _: u32) -> bool {
        false
    }

    fn allocates_zeros(&self) -> bool {
        true
    }

    fn page_size(&self) -> usize {
        PAGE
    }
}

/// The heap, locked. Allocation code cannot panic while holding it, so a
/// poisoned lock is still consistent.
fn heap() -> std::sync::MutexGuard<'static, dlmalloc::Dlmalloc<BigSteps>> {
    HEAP.lock().unwrap_or_else(|e| e.into_inner())
}

const MIN_SHIFT: u32 = 4;
const MAX_SHIFT: u32 = 16;
const MAX_CACHED: usize = 1 << MAX_SHIFT;
const CLASSES: usize = (MAX_SHIFT - MIN_SHIFT + 1) as usize;
/// Bytes each thread keeps per size class before returning blocks to std.
const CACHE_BYTES: usize = 1 << 20;
/// Cached blocks share one alignment, so std can hand them back for any class.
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
fn class(layout: std::alloc::Layout) -> Option<usize> {
    (layout.size() <= MAX_CACHED && layout.align() <= CACHE_ALIGN).then(|| {
        let shift = layout
            .size()
            .max(1 << MIN_SHIFT)
            .next_power_of_two()
            .trailing_zeros();
        (shift - MIN_SHIFT) as usize
    })
}

fn class_layout(class: usize) -> std::alloc::Layout {
    // Sizes are powers of two from 16 to 64 KiB with alignment 16: always valid.
    std::alloc::Layout::from_size_align(1 << (class as u32 + MIN_SHIFT), CACHE_ALIGN)
        .unwrap_or_else(|_| unreachable!())
}

unsafe impl std::alloc::GlobalAlloc for ThreadCache {
    unsafe fn alloc(&self, layout: std::alloc::Layout) -> *mut u8 {
        let Some(c) = class(layout) else {
            return heap().malloc(layout.size(), layout.align());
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
            _ => {
                let l = class_layout(c);
                heap().malloc(l.size(), l.align())
            }
        }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: std::alloc::Layout) {
        let Some(c) = class(layout) else {
            return heap().free(ptr, layout.size(), layout.align());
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
            let l = class_layout(c);
            heap().free(ptr, l.size(), l.align());
        }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: std::alloc::Layout, new_size: usize) -> *mut u8 {
        use std::alloc::Layout;
        let new_layout = Layout::from_size_align_unchecked(new_size, layout.align());
        match (class(layout), class(new_layout)) {
            (None, None) => heap().realloc(ptr, layout.size(), layout.align(), new_size),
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

static CHANNEL_NAME: OnceLock<String> = OnceLock::new();

thread_local! {
    static CHANNEL: RefCell<Option<BroadcastChannel>> = const { RefCell::new(None) };
}

/// Post `[kind, text]` to the page. Kinds: `out`, `log`, `progress`, `error`.
fn post(kind: &str, text: &str) {
    let Some(name) = CHANNEL_NAME.get() else {
        return;
    };
    CHANNEL.with(|c| {
        let mut c = c.borrow_mut();
        if c.is_none() {
            *c = BroadcastChannel::new(name).ok();
        }
        if let Some(channel) = c.as_ref() {
            let msg = Array::of2(&JsValue::from_str(kind), &JsValue::from_str(text));
            let _ = channel.post_message(&msg);
        }
    });
}

/// Target of the crate's `eprintln!` in the browser build.
pub fn print_line(line: String) {
    post("out", &line);
}

struct PageLogger(log::LevelFilter);

impl log::Log for PageLogger {
    fn enabled(&self, metadata: &log::Metadata) -> bool {
        metadata.level() <= self.0
    }

    fn log(&self, record: &log::Record) {
        if self.enabled(record.metadata()) {
            post(
                "log",
                &format!("[{} {}] {}", record.level(), record.target(), record.args()),
            );
        }
    }

    fn flush(&self) {}
}

/// Send `log` records at or above `level` to the page.
pub fn init_logger(level: &str) {
    let level = level.parse().unwrap_or(log::LevelFilter::Warn);
    if log::set_logger(Box::leak(Box::new(PageLogger(level)))).is_ok() {
        log::set_max_level(level);
    }
}

/// Make the user's file at `url` (a `blob:` URL) readable as `path`.
#[wasm_bindgen]
pub fn register_input(path: String, url: String, size: f64) {
    rustqc::fs::register_input(&path, url, size as u64);
}

/// Run `rustqc` with `args` (starting with `rna`), posting output to the
/// `BroadcastChannel` named `channel`. Returns the process exit code.
#[wasm_bindgen]
pub fn run(args: Vec<String>, channel: String) -> i32 {
    let _ = CHANNEL_NAME.set(channel);
    std::panic::set_hook(Box::new(|info| {
        post("error", &format!("RustQC crashed: {info}"))
    }));

    let argv = std::iter::once("rustqc".to_string()).chain(args);
    let cli = match crate::cli::command().try_get_matches_from(argv) {
        Ok(matches) => {
            use clap::FromArgMatches;
            match crate::cli::Cli::from_arg_matches(&matches) {
                Ok(cli) => cli,
                Err(e) => {
                    post("error", &e.to_string());
                    return 2;
                }
            }
        }
        Err(e) => {
            let code = e.exit_code();
            post(
                if code == 0 { "out" } else { "error" },
                &e.render().to_string(),
            );
            return code;
        }
    };
    match crate::run(cli) {
        Ok(()) => 0,
        Err(e) => {
            post("error", &format!("Error: {e:?}"));
            1
        }
    }
}

/// Every file written by [`run`], as `[path, bytes]` pairs sorted by path.
#[wasm_bindgen]
pub fn take_outputs() -> Array {
    rustqc::fs::take_outputs()
        .into_iter()
        .map(|(path, bytes)| {
            Array::of2(
                &JsValue::from_str(&path.to_string_lossy()),
                &Uint8Array::from(bytes.as_slice()),
            )
        })
        .collect()
}

/// Plain-text stand-in for the `console` crate (which has no wasm64 support).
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
                super::post("progress", &msg);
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
