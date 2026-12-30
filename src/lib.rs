//! SeqZarr: sequencing reads of many samples as one Zarr v3 store.
//!
//! `convert` writes a store, `store::Cohort` reads it, `bam` holds a small BAM reader and writer.
pub mod append;
pub mod bam;
pub mod cli;
pub mod codec;
pub mod convert;
pub mod counts;
pub mod detect;
pub mod genome;
pub mod genomes;
pub mod ingest;
pub mod joined;
pub mod map;
mod names;
pub mod proteins;
#[cfg(feature = "python")]
mod py;
pub mod query;
pub mod rans;
pub mod rc;
pub mod remote;
pub mod selection;
pub mod store;
mod texts;
pub mod zarr;
