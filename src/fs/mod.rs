//! Filesystem access for every file RustQC reads or writes.
//!
//! Natively this is `std::fs`. The browser build has no filesystem: inputs are
//! the user's files, registered with `register_input`, and outputs are held in
//! memory until the page collects them with `take_outputs`.

#[cfg(not(target_family = "wasm"))]
pub use std::fs::{canonicalize, create_dir_all, read_to_string, remove_file, write, File};

#[cfg(target_family = "wasm")]
mod web;
#[cfg(target_family = "wasm")]
pub use web::*;
