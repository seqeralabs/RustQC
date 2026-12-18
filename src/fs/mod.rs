//! Filesystem access for every file RustQC reads or writes.
//!
//! This is `std::fs` on every target: the browser builds are Emscripten
//! programs, whose filesystem holds the user's files (WORKERFS) and the
//! outputs (MEMFS). It is kept as one module so a target without a
//! filesystem can swap it out in one place.

pub use std::fs::{canonicalize, create_dir_all, read_to_string, remove_file, write, File};
