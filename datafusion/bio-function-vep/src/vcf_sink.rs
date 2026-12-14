//! VCF output sink for annotate_vep() results.
//!
//! Provides [`annotate_to_vcf`] — a single-call function that reads a VCF,
//! annotates it, and streams results to an output VCF file.

use std::collections::{BTreeMap, HashSet};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{Duration, Instant};

use datafusion::arrow::record_batch::RecordBatch;
use datafusion::common::{DataFusionError, Result};
use datafusion::datasource::TableProvider;
use datafusion::prelude::SessionContext;
use datafusion_bio_format_core::metadata::{
    VCF_FORMAT_KEYS_COLUMN, VCF_HEADER_RAW_LINES_KEY, VCF_INFO_KEYS_COLUMN, VCF_RAW_INFO_COLUMN,
};
use datafusion_bio_format_vcf::header_builder::header_file_format;
use datafusion_bio_format_vcf::serializer::{VcfRecordLine, batch_to_vcf_lines_for_file_format};
use datafusion_bio_format_vcf::table_provider::VcfTableProvider;
use datafusion_bio_format_vcf::{VcfCompressionType, VcfLocalWriter};
use indicatif::{ProgressBar, ProgressStyle};

use crate::annotate_provider::{VEP_SOURCE_FIELD_NAME_KEY, source_field_name};
use crate::cache_source::{CacheMetadata, CacheSourceType};
use crate::pipeline_trace::{self, PipelineTraceValue as TraceValue};

/// Callback invoked after each batch is written to VCF.
/// Arguments: (rows_in_batch, total_rows_written_so_far, total_input_rows).
/// `total_input_rows` is 0 if the count was not computed (show_progress=false).
/// Used by Python wrappers (vepyr) to drive tqdm progress bars in Jupyter.
pub type OnBatchWritten = Box<dyn Fn(usize, usize, usize) + Send + Sync>;

/// Ensembl VEP release/115 default `--buffer_size`.
pub const VEP_DEFAULT_BUFFER_SIZE: usize = 5000;

fn sink_profile_enabled() -> bool {
    std::env::var("VEP_PROFILE").is_ok() || std::env::var("VEP_VCF_PROFILE").is_ok()
}

#[derive(Debug, Default)]
struct VcfSinkProfile {
    stream_next: Duration,
    batch_to_lines: Duration,
    format_wait: Duration,
    write_records: Duration,
    writer_finish: Duration,
    batches: usize,
    rows: usize,
    lines: usize,
    body_chunk_bytes: usize,
    format_jobs: usize,
    format_inflight_max: usize,
    contig_partitions: usize,
    contig_inflight_max: usize,
}

impl VcfSinkProfile {
    fn summary_line(&self) -> String {
        format!(
            "[VEP_PROFILE] vcf_sink_profile batches={} rows={} lines={} body_chunk_bytes={} format_jobs={} format_inflight_max={} contig_partitions={} contig_inflight_max={} stream_next={:.3}s batch_to_lines={:.3}s format_wait={:.3}s write_records={:.3}s writer_finish={:.3}s",
            self.batches,
            self.rows,
            self.lines,
            self.body_chunk_bytes,
            self.format_jobs,
            self.format_inflight_max,
            self.contig_partitions,
            self.contig_inflight_max,
            self.stream_next.as_secs_f64(),
            self.batch_to_lines.as_secs_f64(),
            self.format_wait.as_secs_f64(),
            self.write_records.as_secs_f64(),
            self.writer_finish.as_secs_f64(),
        )
    }
}

#[derive(Debug)]
struct FormattedVcfBatch {
    batch_id: usize,
    input_rows: usize,
    lines: usize,
    bytes: Vec<u8>,
    format_duration: Duration,
    // Keep the body payload charged until the writer drops this batch.
    _memory: Option<crate::output_memory::Hold>,
}

struct VcfBodyTempDir {
    path: PathBuf,
}

impl VcfBodyTempDir {
    fn new() -> Result<Self> {
        let unique = format!(
            "vep_vcf_body_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|duration| duration.as_nanos())
                .unwrap_or(0)
        );
        let path = std::env::temp_dir().join(unique);
        std::fs::create_dir(&path).map_err(|e| {
            DataFusionError::Execution(format!(
                "Failed to create VCF body shard tempdir {}: {e}",
                path.display()
            ))
        })?;
        Ok(Self { path })
    }

    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for VcfBodyTempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.path);
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct VepConcurrencyPlan {
    lookup_partitions: usize,
    spawn_vcf_provider_open: bool,
}

impl VepConcurrencyPlan {
    fn from_config(config: &AnnotateVcfConfig) -> Self {
        // Single `workers` knob: N position-ordered lookup partitions feeding
        // N independent annotation range pipelines, one contig at a time.
        // Correctness for workers>1 relies on the indexed-input guard in
        // annotate_to_vcf (contiguous, position-ordered partitions).
        let lookup_partitions = config.workers.max(1);
        Self {
            lookup_partitions,
            spawn_vcf_provider_open: lookup_partitions > 1,
        }
    }
}

fn vcf_lines_to_body_chunk(lines: Vec<VcfRecordLine>) -> (Vec<u8>, usize) {
    let line_count = lines.len();
    let byte_len = lines.iter().map(|record| record.line.len() + 1).sum();
    let mut bytes = Vec::with_capacity(byte_len);
    for record in lines {
        bytes.extend_from_slice(record.line.as_bytes());
        bytes.push(b'\n');
    }
    (bytes, line_count)
}

/// Published by `ContigAnnotationStream` the instant a contig's shard workers
/// all finish (shards flushed). The assembler thread appends the id range
/// `[first_shard_id, end_shard_id)` — which is contiguous and equals final-VCF
/// position order — and adds `output_lines` to the running body-line total.
pub(crate) struct ContigShardRange {
    pub(crate) first_shard_id: usize,
    pub(crate) end_shard_id: usize,
    pub(crate) output_lines: usize,
}

/// Formatter context + tempdir threaded into the `threads>1` engine workers so
/// each fused worker can serialize its annotated batches directly into its own
/// VCF body shard (`format_vcf_body_chunk` + `BufWriter<File>`), removing the
/// ordered drain / output channel. Derived in `annotate_to_vcf` from the VCF
/// schema (independent of the SQL path) and injected via
/// `AnnotateProvider` → `ContigAnnotationConfig`.
#[derive(Clone)]
pub(crate) struct VcfShardContext {
    pub(crate) vcf_info_fields: Arc<Vec<String>>,
    pub(crate) unique_format_tags: Arc<Vec<String>>,
    pub(crate) sample_names: Arc<Vec<String>>,
    pub(crate) coordinate_zero_based: bool,
    /// The `##fileformat` version of the output header, which decides what an
    /// INFO value has to escape.
    pub(crate) file_format: Arc<str>,
    pub(crate) tempdir: PathBuf,
    /// Output compression for the per-worker shard files. Only ever `Bgzf`
    /// (bgzf output → parallel per-worker compression + raw block concat) or
    /// `Plain` (plain/gzip output → text shards).
    pub(crate) shard_compression: VcfCompressionType,
    /// Running count of input rows annotated across all shard workers. Polled by
    /// `drive_sharded_vcf_annotation` to drive the progress bar / callback
    /// incrementally during annotation (shards are written concurrently and only
    /// concatenated at the end, so this is the only live progress signal).
    pub(crate) rows_done: Arc<std::sync::atomic::AtomicUsize>,
    /// One message per completed contig, in completion (= ascending id) order.
    /// Dropped when annotation finishes, which signals the assembler to finalize.
    pub(crate) contig_done_tx: std::sync::mpsc::Sender<ContigShardRange>,
}

/// The name each projected field is written under: the input's own name for a
/// column the engine renamed, unless the projection already holds a column of
/// that name.
///
/// The exception is an input FORMAT field called `CSQ`. The engine carries it
/// as `fmt_CSQ` and the projection also holds the engine's `CSQ`, so giving it
/// its name back would put two `CSQ` columns in one batch. It keeps the alias;
/// the serializer resolves a FORMAT column through `bio.vcf.field.format_id`,
/// and the record still says `CSQ`.
fn writer_field_names(fields: &datafusion::arrow::datatypes::Fields) -> Vec<String> {
    let own_names: HashSet<&str> = fields
        .iter()
        .filter(|field| !field.metadata().contains_key(VEP_SOURCE_FIELD_NAME_KEY))
        .map(|field| field.name().as_str())
        .collect();
    fields
        .iter()
        .map(|field| {
            let source = source_field_name(field);
            if own_names.contains(source) {
                field.name().clone()
            } else {
                source.to_string()
            }
        })
        .collect()
}

/// Hands the writer the input's columns under the input's own names.
///
/// The engine renames an input column whose name it uses itself (`AF` becomes
/// `INFO_AF`), and the VCF serializer keys everything on the column name: the
/// lookup, the emitted `KEY=` and the carried per-record order. The projection
/// this sink asks for holds no typed annotation column, so inside it the input
/// names are free again and the record is written as the source wrote it.
///
/// An input that already carried `CSQ` had it replaced, not kept: Ensembl VEP
/// removes the existing key and appends its own last
/// (`OutputFactory/VCF.pm`, "nuke existing CSQ field"). The key is therefore
/// taken out of the carried order, which would otherwise pin the new `CSQ` to
/// where the old one stood.
fn restore_input_columns(batch: RecordBatch) -> Result<RecordBatch> {
    use datafusion::arrow::array::{Array, ArrayRef, StringArray};
    use datafusion::arrow::datatypes::{Field, Schema};

    let schema = batch.schema();
    let renamed = schema
        .fields()
        .iter()
        .any(|field| field.metadata().contains_key(VEP_SOURCE_FIELD_NAME_KEY));
    let carried_csq = schema.index_of(VCF_INFO_KEYS_COLUMN).ok().filter(|&idx| {
        batch
            .column(idx)
            .as_any()
            .downcast_ref::<StringArray>()
            .is_some_and(|keys| keys.iter().flatten().any(has_csq_key))
    });
    if !renamed && carried_csq.is_none() {
        return Ok(batch);
    }

    let fields: Vec<Arc<Field>> = schema
        .fields()
        .iter()
        .zip(writer_field_names(schema.fields()))
        .map(|(field, name)| {
            if field.metadata().contains_key(VEP_SOURCE_FIELD_NAME_KEY) {
                let mut metadata = field.metadata().clone();
                metadata.remove(VEP_SOURCE_FIELD_NAME_KEY);
                Arc::new(
                    Field::new(name, field.data_type().clone(), field.is_nullable())
                        .with_metadata(metadata),
                )
            } else {
                Arc::clone(field)
            }
        })
        .collect();
    let mut columns: Vec<ArrayRef> = batch.columns().to_vec();
    if let Some(idx) = carried_csq {
        let keys = columns[idx]
            .as_any()
            .downcast_ref::<StringArray>()
            .expect("checked above");
        let stripped: StringArray = keys
            .iter()
            .map(|keys| {
                keys.map(|keys| {
                    keys.split(';')
                        .filter(|key| *key != "CSQ")
                        .collect::<Vec<_>>()
                        .join(";")
                })
            })
            .collect();
        columns[idx] = Arc::new(stripped);
    }
    Ok(RecordBatch::try_new(
        Arc::new(Schema::new_with_metadata(fields, schema.metadata().clone())),
        columns,
    )?)
}

/// Whether a carried `;`-separated INFO key list names `CSQ`.
///
/// Runs on every record of every input, and almost none carries the key: the
/// substring test settles those without splitting the list.
fn has_csq_key(keys: &str) -> bool {
    keys.contains("CSQ") && keys.split(';').any(|key| key == "CSQ")
}

fn format_vcf_body_chunk(
    batch_id: usize,
    batch: RecordBatch,
    vcf_info_fields: Arc<Vec<String>>,
    unique_format_tags: Arc<Vec<String>>,
    sample_names: Arc<Vec<String>>,
    coordinate_zero_based: bool,
    file_format: &str,
) -> Result<FormattedVcfBatch> {
    let input_rows = batch.num_rows();
    let format_started = Instant::now();
    pipeline_trace::emit(
        "vcf_format",
        "start",
        &[
            ("batch_id", TraceValue::Usize(batch_id)),
            ("rows", TraceValue::Usize(input_rows)),
        ],
    );
    let batch = restore_input_columns(batch)?;
    let arrow_memory = if crate::output_memory::enabled() {
        let bytes = batch
            .column_by_name("CSQ")
            .map_or(0, |column| column.get_buffer_memory_size());
        crate::output_memory::Hold::new(crate::output_memory::Kind::Csq, bytes, input_rows)
    } else {
        None
    };
    let lines = batch_to_vcf_lines_for_file_format(
        &batch,
        vcf_info_fields.as_slice(),
        unique_format_tags.as_slice(),
        sample_names.as_slice(),
        coordinate_zero_based,
        file_format,
    )?;
    let lines_memory = if crate::output_memory::enabled() {
        let bytes = lines.capacity() * std::mem::size_of::<VcfRecordLine>()
            + lines
                .iter()
                .map(|record| record.line.capacity())
                .sum::<usize>();
        crate::output_memory::Hold::new(crate::output_memory::Kind::Lines, bytes, 0)
    } else {
        None
    };
    // Lines own their strings. Release the Arrow CSQ buffers before allocating
    // the contiguous body, rather than keeping three copies of dense output.
    drop(batch);
    drop(arrow_memory);
    // The converter reserves this exact capacity while all owned lines still
    // exist. Keep its charge with the formatted chunk until writing completes.
    let body_memory = if crate::output_memory::enabled() {
        crate::output_memory::Hold::new(
            crate::output_memory::Kind::Body,
            lines.iter().map(|record| record.line.len() + 1).sum(),
            0,
        )
    } else {
        None
    };
    let (bytes, line_count) = vcf_lines_to_body_chunk(lines);
    drop(lines_memory);
    pipeline_trace::emit(
        "vcf_format",
        "done",
        &[
            ("batch_id", TraceValue::Usize(batch_id)),
            ("rows", TraceValue::Usize(input_rows)),
            ("lines", TraceValue::Usize(line_count)),
            ("bytes", TraceValue::Usize(bytes.len())),
            ("elapsed", TraceValue::Duration(format_started.elapsed())),
        ],
    );
    Ok(FormattedVcfBatch {
        batch_id,
        input_rows,
        lines: line_count,
        bytes,
        format_duration: format_started.elapsed(),
        _memory: body_memory,
    })
}

fn write_vcf_body_chunk(writer: &mut VcfLocalWriter, bytes: &[u8]) -> Result<()> {
    if bytes.is_empty() {
        return Ok(());
    }

    let write_result = match writer {
        VcfLocalWriter::Plain(writer) => writer.write_all(bytes),
        VcfLocalWriter::Gzip(writer) => writer.write_all(bytes),
        VcfLocalWriter::Bgzf(writer) => writer.write_all(bytes),
    };

    write_result.map_err(|e| DataFusionError::Execution(format!("Failed to write VCF chunk: {e}")))
}

fn drain_ready_vcf_chunks(
    ready: &mut BTreeMap<usize, FormattedVcfBatch>,
    next_write_batch_id: &mut usize,
    writer: &mut VcfLocalWriter,
    pb: &ProgressBar,
    config: &AnnotateVcfConfig,
    total_input: usize,
    total_rows: &mut usize,
    sink_profile: &mut Option<VcfSinkProfile>,
) -> Result<()> {
    while let Some(chunk) = ready.remove(next_write_batch_id) {
        let write_started = Instant::now();
        write_vcf_body_chunk(writer, &chunk.bytes)?;
        let write_elapsed = write_started.elapsed();
        pipeline_trace::emit(
            "vcf_write",
            "done",
            &[
                ("batch_id", TraceValue::Usize(chunk.batch_id)),
                ("rows", TraceValue::Usize(chunk.input_rows)),
                ("lines", TraceValue::Usize(chunk.lines)),
                ("bytes", TraceValue::Usize(chunk.bytes.len())),
                ("elapsed", TraceValue::Duration(write_elapsed)),
            ],
        );
        if let Some(profile) = sink_profile.as_mut() {
            profile.write_records += write_elapsed;
            profile.batch_to_lines += chunk.format_duration;
            profile.batches += 1;
            profile.rows += chunk.input_rows;
            profile.lines += chunk.lines;
            profile.body_chunk_bytes += chunk.bytes.len();
        }
        *total_rows += chunk.lines;
        pb.inc(chunk.lines as u64);
        if let Some(ref cb) = config.on_batch_written {
            cb(chunk.lines, *total_rows, total_input);
        }
        *next_write_batch_id += 1;
    }

    Ok(())
}

/// Reusable streaming VCF body shard writer: owns a `BufWriter<File>` + the
/// per-batch formatter context, and streams formatted batches into one shard
/// file with no buffering of the batch. Used by the `workers>1` engine workers
/// (which call the sync [`write_batch`](Self::write_batch) inside
/// `block_in_place`).
pub(crate) struct VcfBodyShardWriter {
    /// Owns the shard's output sink. `Plain` for text shards (plain/gzip output),
    /// `Bgzf` for bgzf output — workers compress their own shard in parallel; the
    /// assembler then does a raw block concat. Reuses the bio-formats writer enum
    /// so no direct `noodles-bgzf` dependency is needed here.
    writer: VcfLocalWriter,
    vcf_info_fields: Arc<Vec<String>>,
    unique_format_tags: Arc<Vec<String>>,
    sample_names: Arc<Vec<String>>,
    coordinate_zero_based: bool,
    file_format: Arc<str>,
    batch_id: usize,
    pub(crate) lines: usize,
    pub(crate) input_rows: usize,
    pub(crate) bytes: usize,
}

impl VcfBodyShardWriter {
    pub(crate) fn create(
        path: &Path,
        vcf_info_fields: Arc<Vec<String>>,
        unique_format_tags: Arc<Vec<String>>,
        sample_names: Arc<Vec<String>>,
        coordinate_zero_based: bool,
        file_format: Arc<str>,
        compression: VcfCompressionType,
    ) -> Result<Self> {
        let writer = VcfLocalWriter::with_compression(path, compression)?;
        Ok(Self {
            writer,
            vcf_info_fields,
            unique_format_tags,
            sample_names,
            coordinate_zero_based,
            file_format,
            batch_id: 0,
            lines: 0,
            input_rows: 0,
            bytes: 0,
        })
    }

    /// Format one batch with the owned context and stream it to the shard file.
    /// Synchronous: callers must be on a thread where blocking is acceptable
    /// (the engine workers run inside `block_in_place`). No batch buffering.
    pub(crate) fn write_batch(&mut self, batch: RecordBatch) -> Result<()> {
        let formatted = format_vcf_body_chunk(
            self.batch_id,
            batch,
            Arc::clone(&self.vcf_info_fields),
            Arc::clone(&self.unique_format_tags),
            Arc::clone(&self.sample_names),
            self.coordinate_zero_based,
            &self.file_format,
        )?;
        self.batch_id += 1;
        self.write_formatted(&formatted)?;
        Ok(())
    }

    /// Allocate the next batch id (for callers that format off-thread).
    fn next_batch_id(&mut self) -> usize {
        let id = self.batch_id;
        self.batch_id += 1;
        id
    }

    /// Write already-formatted bytes and accumulate counters. Returns the IO
    /// duration so async callers can attribute write time. Used by
    /// [`write_vcf_partition_body`] which formats via `spawn_blocking`.
    fn write_formatted(&mut self, formatted: &FormattedVcfBatch) -> Result<Duration> {
        let started = Instant::now();
        write_vcf_body_chunk(&mut self.writer, &formatted.bytes)?;
        let elapsed = started.elapsed();
        self.lines += formatted.lines;
        self.input_rows += formatted.input_rows;
        self.bytes += formatted.bytes.len();
        Ok(elapsed)
    }

    pub(crate) fn finish(self) -> Result<()> {
        // Consumes the writer: flushes (Plain) or writes the final BGZF block +
        // 28-byte EOF marker (Bgzf). The assembler strips that trailing EOF when
        // concatenating bgzf shards.
        self.writer.finish()
    }
}

/// Configuration for VCF annotation output.
#[non_exhaustive]
pub struct AnnotateVcfConfig {
    /// Enable all annotation features (80-field CSQ, SIFT, PolyPhen, etc.).
    pub everything: bool,
    /// Emit one consequence per variant (`--pick`).
    pub pick: bool,
    /// Emit one consequence per allele (`--pick_allele`).
    pub pick_allele: bool,
    /// Emit one consequence per gene and retain non-transcript rows (`--per_gene`).
    pub per_gene: bool,
    /// Emit one consequence per allele and gene (`--pick_allele_gene`).
    pub pick_allele_gene: bool,
    /// Add standalone `PICK=1` marker for one consequence per variant.
    pub flag_pick: bool,
    /// Add standalone `PICK=1` marker for one consequence per allele.
    pub flag_pick_allele: bool,
    /// Add standalone `PICK=1` markers for VEP `--flag_pick_allele_gene`.
    /// VEP also marks retained non-transcript regulatory/motif/intergenic rows.
    pub flag_pick_allele_gene: bool,
    /// Override Ensembl VEP's default pick-order ranking.
    pub pick_order: Option<String>,
    /// Use interval-overlap fallback for shifted indels.
    pub extended_probes: bool,
    /// Optional assertion against embedded per-shard cache version metadata.
    pub expected_cache_version: Option<String>,
    /// Path to indexed reference FASTA (required for `everything` / `hgvs`).
    pub reference_fasta_path: Option<String>,
    /// Enable HGVS notation.
    pub hgvs: bool,
    /// Enable transcript HGVS notation explicitly.
    pub hgvsc: bool,
    /// Enable protein HGVS notation explicitly.
    pub hgvsp: bool,
    /// Enable 3' HGVS shifting explicitly.
    pub shift_hgvs: Option<bool>,
    /// Don't URI-escape HGVS output.
    pub no_escape: bool,
    /// Remove version from HGVSp IDs.
    pub remove_hgvsp_version: bool,
    /// Format HGVSp using prediction-style parentheses.
    pub hgvsp_use_prediction: bool,
    /// Use RefSeq cache/transcripts in place of Ensembl transcripts.
    pub refseq: bool,
    /// Use merged Ensembl+RefSeq cache.
    pub merged: bool,
    /// Restrict to GENCODE basic transcripts.
    pub gencode_basic: bool,
    /// Restrict to GENCODE primary transcripts.
    pub gencode_primary: bool,
    /// Keep all RefSeq transcripts, including CCDS/EST-style rows.
    pub all_refseq: bool,
    /// Exclude predicted RefSeq transcripts (XM_/XR_).
    pub exclude_predicted: bool,
    /// Maximum allowed `failed` flag value from cache.
    pub failed: Option<i64>,
    /// Upstream/downstream distance for transcript overlap.
    pub distance: Option<String>,
    /// Number of input variants per VEP-style annotation buffer.
    pub buffer_size: usize,
    /// Maximum number of independent cold-Parquet lookup shards per contig.
    pub target_partitions: usize,
    /// Number of parallel fused window-annotation pipelines within a contig
    /// (`1` = serial). The single annotation-concurrency knob.
    pub workers: usize,
    /// Output compression type.
    pub compression: VcfCompressionType,
    /// Show an indicatif progress bar on stderr (for Rust CLI).
    /// For Python/Jupyter, use `on_batch_written` with tqdm instead.
    pub show_progress: bool,
    /// Optional callback invoked after each batch is written.
    /// Used by Python wrappers to drive tqdm progress bars that work in Jupyter.
    pub on_batch_written: Option<OnBatchWritten>,
    /// Root of a custom-plugin cache (`<root>/plugin/*/manifest.json`). When
    /// `Some`, plugin CSQ fields are appended to output. `None` = disabled
    /// (byte-identical to no-plugin output).
    pub plugin_cache_root: Option<std::path::PathBuf>,
    /// Plugin names in emitted CSQ block order. `None` discovers every plugin
    /// alphabetically; `Some([])` disables plugin output.
    pub plugins: Option<Vec<String>>,
    /// Ordered base CSQ fields to emit, mirroring VEP `--fields`. Custom-plugin
    /// fields are always appended after this block. `None` keeps the full
    /// active layout.
    pub fields: Option<Vec<String>>,
    /// Tool name recorded in the output header's provenance lines, e.g.
    /// `"vepyr"`. `None` records this engine's own crate name. The value only
    /// labels provenance; it never claims the output came from Ensembl VEP.
    pub provenance_tool_name: Option<String>,
    /// Version recorded next to [`Self::provenance_tool_name`]. `None` records
    /// this engine's crate version.
    pub provenance_tool_version: Option<String>,
    /// Reproduce each input record's own INFO key order and FORMAT key list in
    /// the output, instead of the schema's.
    ///
    /// Both are per record and neither survives the typed columns, so without
    /// this the output reorders INFO and drops any FORMAT key whose value is
    /// missing in every sample. Ensembl VEP preserves both by copying the input
    /// line and only appending to INFO, so byte-level agreement with it needs
    /// this on. Costs two dictionary-encoded string columns through the
    /// pipeline.
    pub preserve_record_layout: bool,
    /// Keep records that carry no alternate allele (`ALT=.`) instead of
    /// dropping them, as Ensembl VEP's `--allow_non_variant` does. A kept
    /// record is written with its original line and no `CSQ` key, matching
    /// `OutputFactory/VCF.pm:341-353`. False by default, matching VEP.
    pub allow_non_variant: bool,
    /// The co-located variant lookup, as Ensembl VEP's `--check_existing`,
    /// `--af`, `--af_1kg`, `--af_gnomade`, `--af_gnomadg`, `--max_af` and
    /// `--pubmed` switch it on.
    ///
    /// `everything` implies all of them, so these only matter on their own.
    /// Without them the config could not express a co-located run that was not
    /// an `everything` run: the annotation options JSON is built from this
    /// struct, so a caller asking for `af` alone got neither the lookup nor a
    /// provenance line saying it had asked.
    pub colocated: ColocatedOptions,
}

/// Ensembl VEP's co-located variant switches, each off by default.
///
/// Grouped rather than spread over [`AnnotateVcfConfig`] because they travel
/// together: `everything` turns on the lot, and the annotation engine reads
/// them under these names.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ColocatedOptions {
    /// `--check_existing`: known variant ids for each input variant.
    pub check_existing: bool,
    /// `--af`: the 1000 Genomes global allele frequency.
    pub af: bool,
    /// `--af_1kg`: the 1000 Genomes continental allele frequencies.
    pub af_1kg: bool,
    /// `--af_gnomade`: gnomAD exome allele frequencies.
    pub af_gnomade: bool,
    /// `--af_gnomadg`: gnomAD genome allele frequencies.
    pub af_gnomadg: bool,
    /// `--max_af`: the highest allele frequency across the populations.
    pub max_af: bool,
    /// `--pubmed`: PubMed ids citing each co-located variant.
    pub pubmed: bool,
}

impl ColocatedOptions {
    /// Each switch with the name the annotation options JSON uses, in the
    /// order Ensembl VEP documents them.
    fn as_pairs(&self) -> [(&'static str, bool); 7] {
        [
            ("check_existing", self.check_existing),
            ("af", self.af),
            ("af_1kg", self.af_1kg),
            ("af_gnomade", self.af_gnomade),
            ("af_gnomadg", self.af_gnomadg),
            ("max_af", self.max_af),
            ("pubmed", self.pubmed),
        ]
    }
}

impl Default for AnnotateVcfConfig {
    fn default() -> Self {
        Self {
            everything: false,
            pick: false,
            pick_allele: false,
            per_gene: false,
            pick_allele_gene: false,
            flag_pick: false,
            flag_pick_allele: false,
            flag_pick_allele_gene: false,
            pick_order: None,
            extended_probes: false,
            expected_cache_version: None,
            reference_fasta_path: None,
            hgvs: false,
            hgvsc: false,
            hgvsp: false,
            shift_hgvs: None,
            no_escape: false,
            remove_hgvsp_version: false,
            hgvsp_use_prediction: false,
            refseq: false,
            merged: false,
            gencode_basic: false,
            gencode_primary: false,
            all_refseq: false,
            exclude_predicted: false,
            failed: None,
            distance: None,
            buffer_size: VEP_DEFAULT_BUFFER_SIZE,
            target_partitions: 1,
            workers: 1,
            compression: VcfCompressionType::Plain,
            show_progress: false,
            on_batch_written: None,
            plugin_cache_root: None,
            plugins: None,
            fields: None,
            provenance_tool_name: None,
            provenance_tool_version: None,
            preserve_record_layout: false,
            allow_non_variant: false,
            colocated: ColocatedOptions::default(),
        }
    }
}

impl std::fmt::Debug for AnnotateVcfConfig {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("AnnotateVcfConfig")
            .field("everything", &self.everything)
            .field("buffer_size", &self.buffer_size)
            .field("workers", &self.workers)
            .field("target_partitions", &self.target_partitions)
            .field("compression", &self.compression)
            .field("show_progress", &self.show_progress)
            .field("on_batch_written", &self.on_batch_written.is_some())
            .finish()
    }
}

impl AnnotateVcfConfig {
    fn to_options_json(&self) -> String {
        let mut opts = serde_json::Map::new();
        opts.insert("partitioned".into(), serde_json::Value::Bool(true));
        if self.everything {
            opts.insert("everything".into(), serde_json::Value::Bool(true));
        }
        for (key, enabled) in [
            ("pick", self.pick),
            ("pick_allele", self.pick_allele),
            ("per_gene", self.per_gene),
            ("pick_allele_gene", self.pick_allele_gene),
            ("flag_pick", self.flag_pick),
            ("flag_pick_allele", self.flag_pick_allele),
            ("flag_pick_allele_gene", self.flag_pick_allele_gene),
            ("allow_non_variant", self.allow_non_variant),
        ] {
            if enabled {
                opts.insert(key.into(), serde_json::Value::Bool(true));
            }
        }
        // `everything` already implies the lot, so they are written only when
        // asked for on their own. A run that sets none emits what it always
        // did, which keeps existing headers byte-reproducible.
        if !self.everything {
            for (key, enabled) in self.colocated.as_pairs() {
                if enabled {
                    opts.insert(key.into(), serde_json::Value::Bool(true));
                }
            }
        }
        if let Some(ref pick_order) = self.pick_order {
            opts.insert(
                "pick_order".into(),
                serde_json::Value::String(pick_order.clone()),
            );
        }
        if self.extended_probes {
            opts.insert("extended_probes".into(), serde_json::Value::Bool(true));
        }
        if let Some(ref expected_cache_version) = self.expected_cache_version {
            opts.insert(
                "expected_cache_version".into(),
                serde_json::Value::String(expected_cache_version.clone()),
            );
        }
        if let Some(ref fasta) = self.reference_fasta_path {
            opts.insert(
                "reference_fasta_path".into(),
                serde_json::Value::String(fasta.clone()),
            );
        }
        if self.hgvs {
            opts.insert("hgvs".into(), serde_json::Value::Bool(true));
        }
        if self.hgvsc {
            opts.insert("hgvsc".into(), serde_json::Value::Bool(true));
        }
        if self.hgvsp {
            opts.insert("hgvsp".into(), serde_json::Value::Bool(true));
        }
        if let Some(shift_hgvs) = self.shift_hgvs {
            opts.insert("shift_hgvs".into(), serde_json::Value::Bool(shift_hgvs));
        }
        if self.no_escape {
            opts.insert("no_escape".into(), serde_json::Value::Bool(true));
        }
        if self.remove_hgvsp_version {
            opts.insert("remove_hgvsp_version".into(), serde_json::Value::Bool(true));
        }
        if self.hgvsp_use_prediction {
            opts.insert("hgvsp_use_prediction".into(), serde_json::Value::Bool(true));
        }
        if self.gencode_basic {
            opts.insert("gencode_basic".into(), serde_json::Value::Bool(true));
        }
        if self.gencode_primary {
            opts.insert("gencode_primary".into(), serde_json::Value::Bool(true));
        }
        if self.all_refseq {
            opts.insert("all_refseq".into(), serde_json::Value::Bool(true));
        }
        if self.exclude_predicted {
            opts.insert("exclude_predicted".into(), serde_json::Value::Bool(true));
        }
        if let Some(failed) = self.failed {
            opts.insert(
                "failed".into(),
                serde_json::Value::Number(serde_json::Number::from(failed)),
            );
        }
        if let Some(ref dist) = self.distance {
            opts.insert("distance".into(), serde_json::Value::String(dist.clone()));
        }
        opts.insert(
            "buffer_size".into(),
            serde_json::Value::Number(serde_json::Number::from(self.buffer_size)),
        );
        opts.insert(
            "target_partitions".into(),
            serde_json::Value::Number(serde_json::Number::from(self.target_partitions.max(1))),
        );
        opts.insert(
            "workers".into(),
            serde_json::Value::Number(serde_json::Number::from(self.workers.max(1))),
        );
        // Custom-plugin cache root flows to the annotate_vep UDTF (workers=1 / SQL
        // path) via options_json, mirroring every other config field. The sharded
        // (workers>1) path passes it via `with_plugin_cache_root` instead.
        if let Some(ref root) = self.plugin_cache_root {
            opts.insert(
                "plugin_cache_root".into(),
                serde_json::Value::String(root.to_string_lossy().into_owned()),
            );
        }
        if let Some(ref plugins) = self.plugins {
            opts.insert(
                "plugins".into(),
                serde_json::Value::Array(
                    plugins
                        .iter()
                        .cloned()
                        .map(serde_json::Value::String)
                        .collect(),
                ),
            );
        }
        if let Some(ref fields) = self.fields {
            opts.insert(
                "fields".into(),
                serde_json::Value::Array(
                    fields
                        .iter()
                        .cloned()
                        .map(serde_json::Value::String)
                        .collect(),
                ),
            );
        }
        serde_json::to_string(&serde_json::Value::Object(opts)).unwrap()
    }

    /// `to_options_json` plus the `cache_format` the engine validates; the
    /// Parquet cache is the only format, so this is a constant.
    fn to_options_json_with_cache_format(&self) -> String {
        let mut value: serde_json::Value =
            serde_json::from_str(&self.to_options_json()).expect("generated options JSON is valid");
        if let Some(opts) = value.as_object_mut() {
            opts.insert(
                "cache_format".into(),
                serde_json::Value::String(CACHE_FORMAT.to_string()),
            );
        }
        value.to_string()
    }

    fn include_pick_output(&self) -> bool {
        self.flag_pick || self.flag_pick_allele || self.flag_pick_allele_gene
    }
}

/// The only cache format; recorded in provenance and passed to the engine.
const CACHE_FORMAT: &str = "parquet";

fn cache_metadata_from_cache_source(cache_source: &str) -> Result<CacheMetadata> {
    #[cfg(feature = "parquet-cache")]
    {
        CacheMetadata::from_partitioned_cache(cache_source)
    }
    #[cfg(not(feature = "parquet-cache"))]
    {
        let _ = cache_source;
        Err(DataFusionError::Plan(
            "annotate_to_vcf(): Parquet cache source metadata requires the parquet-cache feature"
                .to_string(),
        ))
    }
}

/// Header lines recording how this run was configured, so its output can be
/// reproduced.
///
/// Deliberately excludes a wall-clock timestamp. Ensembl VEP writes one into
/// its `##VEP=` line, which makes VEP's own output differ byte for byte between
/// two identical runs; omitting it keeps annotation output byte-reproducible.
///
/// Deliberately does not write a `##VEP=` line. That would assert Ensembl VEP
/// produced the file, at a time it did not run, from a path that may not exist
/// — a false entry in an audit trail. It would not buy byte parity either,
/// because VEP's timestamp differs every run.
///
/// The Ensembl cache's data-source versions (gnomAD, ClinVar, dbSNP, GENCODE,
/// SIFT, PolyPhen …) determine what is inside `CSQ` and belong here, but are
/// dropped when a raw cache is converted, so they are not yet available at
/// annotation time. Tracked separately.
/// Marks this engine's own identity inside a provenance line, independent of the
/// configurable tool name, so a run can recognise provenance an earlier run wrote
/// under a different label.
const ENGINE_MARKER_ATTR: &str = concat!("engine=\"", env!("CARGO_PKG_NAME"), " ");
const ENGINE_MARKER_JSON: &str = concat!("\"engine\":\"", env!("CARGO_PKG_NAME"), "\"");

/// The fixed header key this module writes provenance under.
///
/// Deliberately not configurable. A configurable key cannot be recognised again
/// on re-annotation except by inspecting line content, and every content-based
/// rule tried here was either too loose (deleting unrelated source metadata that
/// merely mentioned the engine) or too tight. A fixed key makes stripping an
/// exact match, which is also how Ensembl VEP handles its own `##VEP` lines.
///
/// The caller's product name is recorded as a `tool` attribute instead, so it is
/// still visible without being load-bearing.
const PROVENANCE_KEY: &str = env!("CARGO_PKG_NAME");

/// Renders `value` so it stays inside one quoted attribute on one header line.
///
/// A VCF header line is a single physical line, so a value carrying a newline —
/// legal in a Unix path — would otherwise write extra lines and let a path
/// inject arbitrary metadata. Backslashes and quotes are escaped so the
/// attribute boundary stays unambiguous; remaining control characters have no
/// representation and are dropped.
fn escape_header_attribute(value: &str) -> String {
    let mut out = String::with_capacity(value.len());
    for c in value.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '"' => out.push_str("\\\""),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c.is_control() => {}
            c => out.push(c),
        }
    }
    out
}

/// Renders an unstructured VCF meta-information value on exactly one physical
/// line. If the sanitized value begins with `<`, it is quoted so it cannot be
/// confused with an arbitrary structured `##KEY=<...>` declaration during
/// re-annotation; quotes and backslashes are escaped in that quoted form.
/// Otherwise they have no delimiter meaning and are preserved. Control
/// characters are escaped (or, for other controls, removed) in both forms.
fn sanitize_unstructured_header_value(value: &str) -> String {
    let mut out = String::with_capacity(value.len());
    for c in value.chars() {
        match c {
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c.is_control() => {}
            c => out.push(c),
        }
    }
    if out.starts_with('<') {
        format!("\"{}\"", escape_header_attribute(value))
    } else {
        out
    }
}

/// True when `line` is provenance describing a `CSQ` field that is about to be
/// replaced, and so must not be carried into the new header.
///
/// Exact-key matching on both this module's fixed key and Ensembl VEP's, so no
/// source metadata can be deleted by resembling provenance.
/// The input's own `##INFO=<ID=CSQ,...>` line, in any case: Ensembl VEP's test is
/// `/ID=$fieldname,/i`. Anchored to an INFO declaration of exactly that id, which
/// VEP's is not, so that `ID=myCSQ,` and a FORMAT field called CSQ are kept.
fn is_input_csq_declaration(line: &str) -> bool {
    const PREFIX: &str = "##INFO=<ID=CSQ,";
    line.get(..PREFIX.len())
        .is_some_and(|head| head.eq_ignore_ascii_case(PREFIX))
}

fn is_stale_provenance_line(line: &str) -> bool {
    [
        format!("##{PROVENANCE_KEY}="),
        format!("##{PROVENANCE_KEY}-command-line="),
        "##VEP=".to_string(),
        "##VEP-command-line=".to_string(),
    ]
    .iter()
    .any(|prefix| line.starts_with(prefix.as_str()))
}

/// Replace metadata owned by this annotation run while preserving unrelated
/// source header lines byte-for-byte and in their original order.
///
/// Plugin field headers use the non-structured `##<FIELD>=<description>` form,
/// so an already annotated input can contain declarations for the fields this
/// run is about to emit. Remove every exact unstructured emitted-field key
/// first, including fields whose new manifest intentionally has no description,
/// while preserving arbitrary structured source declarations; then append the
/// current descriptions and provenance exactly once.
///
/// Merges this run's plugin field lines and provenance into a source header.
///
/// Public so that a caller writing the VCF itself gets the same header the sink
/// writes; see [`annotation_header_lines`] for the whole step.
pub fn merge_annotation_header_lines(
    existing: Vec<String>,
    plugin_field_names: &[String],
    plugin_field_descriptions: &[(String, String)],
    provenance: Vec<String>,
) -> Vec<String> {
    let emitted_fields: HashSet<&str> = plugin_field_names.iter().map(String::as_str).collect();
    let mut lines: Vec<String> = existing
        .into_iter()
        .filter(|line| {
            // The input's own CSQ declaration describes the field this run
            // replaces. Ensembl VEP drops it with the provenance
            // (`OutputFactory/VCF.pm`: `unless /ID=$fieldname,/i || /^##VEP/`).
            if is_stale_provenance_line(line) || is_input_csq_declaration(line) {
                return false;
            }
            let Some((key, value)) = line
                .strip_prefix("##")
                .and_then(|line| line.split_once('='))
            else {
                return true;
            };
            // VCF permits arbitrary structured meta-information keys, not just
            // INFO/FORMAT/etc. Preserve every structured declaration. Plugin
            // descriptions that naturally begin with `<` are emitted quoted
            // above, so a plugin-owned line can never enter this branch.
            value.starts_with('<') || !emitted_fields.contains(key)
        })
        .collect();
    lines.extend(
        plugin_field_descriptions
            .iter()
            .map(|(field, description)| {
                format!(
                    "##{field}={}",
                    sanitize_unstructured_header_value(description)
                )
            }),
    );
    lines.extend(provenance);
    lines
}

/// The two provenance header lines of an annotated VCF: which engine, cache and
/// options produced its `CSQ`.
///
/// `output_vcf` is `None` for a caller that hands the annotated batches on
/// instead of writing a file here. The command line then records neither
/// `output` nor `compression`, which such a caller does not have, rather than
/// invented values. Everything else is identical to what the sink writes.
///
/// The provenance key is fixed to this crate's name and is not configurable, so
/// no caller can make the lines claim to be another tool's.
///
/// Crate-private because it takes the resolved cache type; outside callers go
/// through [`annotation_header_lines`], which resolves it from the cache.
pub(crate) fn provenance_header_lines(
    input_vcf: &str,
    cache_source: &str,
    output_vcf: Option<&str>,
    config: &AnnotateVcfConfig,
    cache_source_type: CacheSourceType,
) -> Vec<String> {
    let mut identity = format!(
        "##{PROVENANCE_KEY}=\"{}\" cache=\"{}\" cache_type=\"{}\" cache_format=\"{}\"",
        env!("CARGO_PKG_VERSION"),
        escape_header_attribute(cache_source),
        cache_source_type.as_str(),
        escape_header_attribute(CACHE_FORMAT),
    );

    // The caller's product name, recorded but not load-bearing.
    if let Some(name) = config.provenance_tool_name.as_deref() {
        let version = config
            .provenance_tool_version
            .as_deref()
            .unwrap_or(env!("CARGO_PKG_VERSION"));
        identity.push_str(&format!(
            " tool=\"{} {}\"",
            escape_header_attribute(name),
            escape_header_attribute(version),
        ));
    }

    // The pinned VEP code/cache pair this run reproduces. Only stated when the
    // cache version is known up front; an unpinned run says nothing rather than
    // guessing.
    if let Some(cache_version) = config.expected_cache_version.as_deref()
        && let Ok(target) = crate::vep_semantics::target_for_cache_version(cache_version)
    {
        identity.push_str(&format!(
            " cache_version=\"{}\" vep_codebase=\"{}\" api=\"{}\" ensembl={}.{} \
             ensembl-variation={}.{}",
            target.cache_version,
            target.vep_codebase_version,
            target.api_version,
            target.cache_version,
            target.ensembl_core_revision,
            target.cache_version,
            target.ensembl_variation_revision,
        ));
    }

    // `compression` selects the output writer but is sink-only, so it is absent
    // from the options JSON; without it two runs producing different files would
    // record identical provenance.
    let compression = match config.compression {
        VcfCompressionType::Plain => "plain",
        VcfCompressionType::Gzip => "gzip",
        VcfCompressionType::Bgzf => "bgzf",
    };

    // Built key by key, in the order the sink has always written them: this
    // serde_json keeps insertion order, and the line is part of a header that
    // has to stay byte-reproducible. `compression` and `output` are sink-only
    // facts and are left out, not invented, for a caller with no output file.
    let mut invocation = serde_json::Map::new();
    invocation.insert("engine".into(), env!("CARGO_PKG_NAME").into());
    if output_vcf.is_some() {
        invocation.insert("compression".into(), compression.into());
    }
    invocation.insert("input".into(), input_vcf.into());
    if let Some(output_vcf) = output_vcf {
        invocation.insert("output".into(), output_vcf.into());
    }
    invocation.insert("cache".into(), cache_source.into());
    invocation.insert(
        "reference_fasta".into(),
        serde_json::json!(config.reference_fasta_path),
    );
    invocation.insert(
        "plugin_cache_root".into(),
        serde_json::json!(
            config
                .plugin_cache_root
                .as_ref()
                .map(|p| p.display().to_string())
        ),
    );
    invocation.insert(
        "options".into(),
        serde_json::from_str::<serde_json::Value>(&config.to_options_json_with_cache_format())
            .unwrap_or(serde_json::Value::Null),
    );
    let invocation = serde_json::Value::Object(invocation);

    vec![
        identity,
        format!("##{PROVENANCE_KEY}-command-line='{invocation}'"),
    ]
}

/// The header lines of an annotated VCF, given the source's own `##` lines.
///
/// This is everything the sink does to the header before the writer re-declares
/// `CSQ`: plugin field lines as Ensembl VEP writes them, this run's provenance
/// after the input's own lines, and any provenance or plugin lines left by an
/// earlier annotation removed, since they describe a `CSQ` that is being
/// replaced. A caller that writes the VCF itself passes `output_vcf: None`.
///
/// `cache_source` has to be an existing cache: its type (Ensembl, RefSeq or
/// merged) is read from it and recorded, and an unreadable cache is an error.
///
/// Returns the lines and, beside them, the `CSQ` description the sink would
/// write. A caller writing its own VCF has to declare `CSQ` itself and cannot
/// derive the field list: it follows `everything`, the cache source type, the
/// pick options and the selected plugins' manifests. Handing over the same
/// string [`annotate_to_vcf`] uses keeps the two paths from describing one run
/// differently.
///
/// The lines do **not** include the `CSQ` line: the sink places it itself, and
/// returning it here would have that path declare it twice.
pub fn annotation_header_lines(
    existing: Vec<String>,
    input_vcf: &str,
    cache_source: &str,
    output_vcf: Option<&str>,
    config: &AnnotateVcfConfig,
) -> Result<(Vec<String>, String)> {
    let cache_metadata = cache_metadata_from_cache_source(cache_source)?;
    annotation_header_lines_with_csq_for(
        existing,
        input_vcf,
        cache_source,
        output_vcf,
        config,
        cache_metadata,
    )
}

/// [`annotation_header_lines`] for a caller that already resolved the cache
/// type.
fn annotation_header_lines_with_csq_for(
    existing: Vec<String>,
    input_vcf: &str,
    cache_source: &str,
    output_vcf: Option<&str>,
    config: &AnnotateVcfConfig,
    cache_metadata: impl Into<CacheMetadata>,
) -> Result<(Vec<String>, String)> {
    let cache_metadata = cache_metadata.into();
    let lines = annotation_header_lines_for(
        existing,
        input_vcf,
        cache_source,
        output_vcf,
        config,
        cache_metadata.source_type,
    )?;
    let description = csq_header_description(config, cache_metadata)?;
    Ok((lines, description))
}

/// [`annotation_header_lines`] for a caller that already resolved the cache type.
fn annotation_header_lines_for(
    existing: Vec<String>,
    input_vcf: &str,
    cache_source: &str,
    output_vcf: Option<&str>,
    config: &AnnotateVcfConfig,
    cache_source_type: CacheSourceType,
) -> Result<Vec<String>> {
    // Ensembl VEP writes one `##<FIELD>=<description>` line per plugin field
    // (from the plugin's `get_header_info()`), ahead of its provenance.
    #[cfg(feature = "parquet-cache")]
    let (plugin_field_names, plugin_field_descriptions) =
        if let Some(root) = config.plugin_cache_root.as_ref() {
            (
                // Clean up declarations from every cached plugin, not only
                // the selected subset. Otherwise re-annotating A+B with B
                // leaves A's stale unstructured header lines behind.
                crate::plugin_cache::registry::PluginRegistry::field_names_for_cleanup(root),
                crate::plugin_cache::registry::PluginRegistry::field_descriptions(
                    root,
                    config.plugins.as_deref(),
                )?,
            )
        } else {
            Default::default()
        };
    #[cfg(not(feature = "parquet-cache"))]
    let (plugin_field_names, plugin_field_descriptions): (Vec<String>, Vec<(String, String)>) =
        Default::default();

    let lines = merge_annotation_header_lines(
        existing,
        &plugin_field_names,
        &plugin_field_descriptions,
        provenance_header_lines(
            input_vcf,
            cache_source,
            output_vcf,
            config,
            cache_source_type,
        ),
    );
    Ok(lines)
}

fn validate_planned_cache_layout(
    schema: &datafusion::arrow::datatypes::Schema,
    expected: CacheMetadata,
) -> Result<()> {
    let actual = schema
        .field_with_name("CSQ")?
        .metadata()
        .get(crate::cache_source::ANNOTATION_CACHE_LAYOUT_KEY);
    if actual.map(String::as_str) != Some(expected.layout_identity().as_str()) {
        return Err(DataFusionError::Plan(format!(
            "annotate_to_vcf(): cache reference layout changed while planning: expected {}, got {actual:?}",
            expected.layout_identity()
        )));
    }
    Ok(())
}

fn csq_header_description(
    config: &AnnotateVcfConfig,
    cache_metadata: impl Into<CacheMetadata>,
) -> Result<String> {
    let cache_metadata = cache_metadata.into();
    let cache_source_type = cache_metadata.source_type;
    let full_field_names = crate::golden_benchmark::csq_field_names_with_reference_policy(
        config.everything,
        cache_source_type == CacheSourceType::RefSeq,
        cache_source_type == CacheSourceType::Merged,
        config.include_pick_output(),
        cache_metadata.bam_edited,
    );
    let selected_field_names = config
        .fields
        .as_deref()
        .map(|requested| {
            crate::golden_benchmark::resolve_csq_field_selection_with_reference_policy(
                config.everything,
                cache_source_type == CacheSourceType::RefSeq,
                cache_source_type == CacheSourceType::Merged,
                config.include_pick_output(),
                cache_metadata.bam_edited,
                requested,
            )
            .map(|(names, _)| names)
        })
        .transpose()?;
    let mut format_list = selected_field_names
        .as_deref()
        .unwrap_or(&full_field_names)
        .join("|");
    // Trailing custom-plugin CSQ fields (spec §5): read cheaply from manifests.
    #[cfg(feature = "parquet-cache")]
    if let Some(root) = &config.plugin_cache_root {
        for name in crate::plugin_cache::registry::PluginRegistry::field_names(
            root,
            config.plugins.as_deref(),
        )? {
            format_list.push('|');
            format_list.push_str(&name);
        }
    }
    // Byte-identical to the line Ensembl VEP writes in OutputFactory/VCF.pm.
    // Downstream tooling matches on this prefix, so it must not be reworded.
    Ok(format!(
        "Consequence annotations from Ensembl VEP. Format: {format_list}"
    ))
}

/// Canonical 28-byte BGZF end-of-file marker (an empty BGZF block, SAM spec).
/// Every finished bgzf file (`VcfLocalWriter::Bgzf::finish()`) ends with exactly
/// these bytes. Written once, at the very end of an assembled BGZF file; stripped
/// from each shard/header piece before concatenation.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Read a finished bgzf file and return its bytes with the trailing 28-byte EOF
/// marker removed, ready for raw concatenation into a larger bgzf stream.
/// Read a small finished bgzf file (the header) whole and return its bytes with
/// the trailing 28-byte EOF marker removed. Used only for the header, which is
/// tiny; shards stream via [`append_bgzf_shard`] instead. The EOF check is a real
/// runtime error (not a `debug_assert`) so it holds in release builds.
fn bgzf_blocks_no_eof(path: &Path) -> Result<Vec<u8>> {
    let mut bytes = std::fs::read(path).map_err(|e| {
        DataFusionError::Execution(format!("read bgzf file {}: {e}", path.display()))
    })?;
    if bytes.len() < BGZF_EOF.len() || bytes[bytes.len() - BGZF_EOF.len()..] != BGZF_EOF {
        return Err(DataFusionError::Execution(format!(
            "bgzf file {} does not end with the canonical EOF marker",
            path.display()
        )));
    }
    let keep = bytes.len() - BGZF_EOF.len();
    bytes.truncate(keep);
    Ok(bytes)
}

/// Append a finished bgzf shard file to `out`, stripping its trailing 28-byte EOF
/// marker, streaming the body in `buf`-sized chunks so a large shard is never
/// loaded whole into memory (mirrors the plain assembler's bounded-buffer copy).
/// Uses the file length to locate the marker, then reads + validates it. Returns
/// a real runtime error (holds in release) if the shard is shorter than the
/// marker or does not end with it — never silently truncating corrupt input.
fn append_bgzf_shard<W: Write>(path: &Path, out: &mut W, buf: &mut [u8]) -> Result<()> {
    let mut f = std::fs::File::open(path).map_err(|e| {
        DataFusionError::Execution(format!("assembler open bgzf shard {}: {e}", path.display()))
    })?;
    let total = f
        .metadata()
        .map_err(|e| {
            DataFusionError::Execution(format!("assembler stat bgzf shard {}: {e}", path.display()))
        })?
        .len();
    let eof_len = BGZF_EOF.len() as u64;
    if total < eof_len {
        return Err(DataFusionError::Execution(format!(
            "bgzf shard {} is {total} bytes, shorter than the canonical EOF marker",
            path.display()
        )));
    }
    // Stream the body (everything except the trailing EOF marker) in bounded chunks.
    let mut remaining = total - eof_len;
    while remaining > 0 {
        let want = remaining.min(buf.len() as u64) as usize;
        f.read_exact(&mut buf[..want]).map_err(|e| {
            DataFusionError::Execution(format!("assembler read bgzf shard {}: {e}", path.display()))
        })?;
        out.write_all(&buf[..want])
            .map_err(|e| DataFusionError::Execution(format!("assembler write bgzf shard: {e}")))?;
        remaining -= want as u64;
    }
    // Read + validate the trailing EOF marker; never write it (the assembler emits
    // exactly one canonical EOF at the very end of the assembled file).
    let mut marker = [0u8; 28]; // == BGZF_EOF.len()
    f.read_exact(&mut marker).map_err(|e| {
        DataFusionError::Execution(format!(
            "assembler read bgzf EOF of {}: {e}",
            path.display()
        ))
    })?;
    if marker != BGZF_EOF {
        return Err(DataFusionError::Execution(format!(
            "bgzf shard {} does not end with the canonical EOF marker",
            path.display()
        )));
    }
    Ok(())
}

/// Dedicated assembler thread for Plain/Gzip output. Owns the header-primed
/// `VcfLocalWriter` (targeting `temp_output`) and appends each completed contig's
/// shard range — in arrival (= ascending id = position) order — as raw body
/// bytes (Plain = byte copy; Gzip = compress-on-append). Runs concurrently with
/// the next contig's prepare + annotation, so the copy overlaps rather than
/// tailing after 100%. On channel close (annotation finished, no error) it
/// finalizes the writer and atomically renames `temp_output` → `final_output`.
/// Returns the total body-line count (summed from worker-reported `output_lines`,
/// so no re-scan). Never advances the progress bar (already driven by rows_done).
fn run_assembler_thread(
    mut writer: VcfLocalWriter,
    final_output: PathBuf,
    temp_output: PathBuf,
    tempdir: PathBuf,
    rx: std::sync::mpsc::Receiver<ContigShardRange>,
    finalize: Arc<std::sync::atomic::AtomicBool>,
) -> std::thread::JoinHandle<Result<usize>> {
    std::thread::spawn(move || -> Result<usize> {
        let mut total_lines = 0usize;
        let mut buffer = vec![0u8; 8 * 1024 * 1024];
        while let Ok(range) = rx.recv() {
            for id in range.first_shard_id..range.end_shard_id {
                let path = tempdir.join(format!("partition_{id:04}.vcf.body"));
                let mut f = std::fs::File::open(&path).map_err(|e| {
                    DataFusionError::Execution(format!(
                        "assembler open shard {}: {e}",
                        path.display()
                    ))
                })?;
                loop {
                    let n = f.read(&mut buffer).map_err(|e| {
                        DataFusionError::Execution(format!(
                            "assembler read shard {}: {e}",
                            path.display()
                        ))
                    })?;
                    if n == 0 {
                        break;
                    }
                    write_vcf_body_chunk(&mut writer, &buffer[..n])?;
                }
                let _ = std::fs::remove_file(&path);
            }
            total_lines += range.output_lines;
        }
        // Channel closed. Finalize (finish + atomic rename) ONLY if the driver
        // signalled success; otherwise the run failed mid-annotation and this temp
        // holds only the contigs completed before the error — discard it so no
        // truncated-but-valid-looking VCF is ever renamed into the output path.
        if !finalize.load(std::sync::atomic::Ordering::Acquire) {
            drop(writer);
            let _ = std::fs::remove_file(&temp_output);
            return Ok(0);
        }
        writer.finish()?;
        std::fs::rename(&temp_output, &final_output).map_err(|e| {
            DataFusionError::Execution(format!(
                "assembler rename {} -> {}: {e}",
                temp_output.display(),
                final_output.display()
            ))
        })?;
        Ok(total_lines)
    })
}

/// Dedicated assembler thread for BGZF output. Shards are already bgzf-compressed
/// (by the workers, in parallel), so this owns a RAW `BufWriter<File>` — it must
/// NOT re-compress. It writes the pre-compressed `header_blocks`, then for each
/// completed contig range raw-appends every shard minus its trailing 28-byte EOF
/// marker, then writes one canonical `BGZF_EOF`, flushes, and atomically renames.
/// Returns the total body-line count (worker-reported). Concurrent with the next
/// contig's prepare + annotation, exactly like the Plain assembler.
fn run_assembler_thread_bgzf(
    temp_output: PathBuf,
    final_output: PathBuf,
    tempdir: PathBuf,
    header_blocks: Vec<u8>,
    rx: std::sync::mpsc::Receiver<ContigShardRange>,
    finalize: Arc<std::sync::atomic::AtomicBool>,
) -> std::thread::JoinHandle<Result<usize>> {
    std::thread::spawn(move || -> Result<usize> {
        let file = std::fs::File::create(&temp_output).map_err(|e| {
            DataFusionError::Execution(format!("assembler create {}: {e}", temp_output.display()))
        })?;
        let mut out = std::io::BufWriter::new(file);
        out.write_all(&header_blocks)
            .map_err(|e| DataFusionError::Execution(format!("assembler write header: {e}")))?;
        let mut total_lines = 0usize;
        let mut buffer = vec![0u8; 8 * 1024 * 1024];
        while let Ok(range) = rx.recv() {
            for id in range.first_shard_id..range.end_shard_id {
                let path = tempdir.join(format!("partition_{id:04}.vcf.body"));
                append_bgzf_shard(&path, &mut out, &mut buffer)?;
                let _ = std::fs::remove_file(&path);
            }
            total_lines += range.output_lines;
        }
        // Channel closed. Discard the partial temp on a mid-run failure (see the
        // plain assembler) — do NOT write the EOF or rename a truncated file.
        if !finalize.load(std::sync::atomic::Ordering::Acquire) {
            drop(out);
            let _ = std::fs::remove_file(&temp_output);
            return Ok(0);
        }
        out.write_all(&BGZF_EOF)
            .map_err(|e| DataFusionError::Execution(format!("assembler write EOF: {e}")))?;
        out.flush()
            .map_err(|e| DataFusionError::Execution(format!("assembler flush: {e}")))?;
        drop(out);
        std::fs::rename(&temp_output, &final_output).map_err(|e| {
            DataFusionError::Execution(format!(
                "assembler rename {} -> {}: {e}",
                temp_output.display(),
                final_output.display()
            ))
        })?;
        Ok(total_lines)
    })
}

/// The fixed VCF columns, by the reader's column names.
const CORE_VCF_COLUMNS: [&str; 8] = [
    "chrom", "start", "end", "id", "ref", "alt", "qual", "filter",
];

/// Name of the struct column the VCF reader nests a multisample input's FORMAT
/// data in.
const GENOTYPES_COLUMN: &str = "genotypes";

/// The input VCF's columns the annotated output carries, by role.
#[derive(Debug, PartialEq)]
struct InputVcfColumns {
    /// INFO columns, by column name.
    info_fields: Vec<String>,
    /// The FORMAT columns to project: a single-sample input's flat FORMAT
    /// columns, or a multisample input's one `genotypes` struct.
    format_fields: Vec<String>,
    /// The FORMAT keys written to each record, in order.
    format_tags: Vec<String>,
    /// The sample columns, in input order.
    sample_names: Vec<String>,
}

/// Sorts the input VCF's columns into INFO and FORMAT data, and finds the
/// FORMAT keys and sample names the output records carry.
///
/// A multisample input arrives with its FORMAT data nested in one `genotypes`
/// struct, whose children are the FORMAT keys; the sample names come from the
/// schema's `bio.vcf.samples` metadata. A single-sample input has one flat
/// column per FORMAT key.
fn classify_input_vcf_columns(
    vcf_schema: &datafusion::arrow::datatypes::Schema,
    core_vcf: &[&str],
) -> InputVcfColumns {
    use datafusion::arrow::datatypes::DataType;

    let mut info_fields: Vec<String> = Vec::new();
    let mut format_fields: Vec<String> = Vec::new();
    // Sample names guessed from flat `{sample}_{key}` FORMAT column names, for
    // a schema without the reader's sample list.
    let mut inferred_samples: Vec<String> = Vec::new();

    // The FORMAT keys of a multisample input, which the reader nests in one
    // `genotypes` struct (one list per key, one item per sample).
    let mut nested_tags: Option<Vec<String>> = None;

    for field in vcf_schema.fields() {
        let name = field.name().as_str();
        if core_vcf.contains(&name) {
            continue;
        }
        // The name alone does not make it that struct: a VCF may declare an
        // INFO field called `genotypes`, and that one is an ordinary column.
        if name == GENOTYPES_COLUMN
            && let DataType::Struct(children) = field.data_type()
        {
            nested_tags = Some(children.iter().map(|child| child.name().clone()).collect());
            format_fields.push(name.to_string());
            continue;
        }
        match field
            .metadata()
            .get("bio.vcf.field.field_type")
            .map(|s| s.as_str())
        {
            Some("INFO") => {
                info_fields.push(name.to_string());
            }
            Some("FORMAT") => {
                if let Some(format_id) = field.metadata().get("bio.vcf.field.format_id") {
                    if name.len() > format_id.len() + 1 && name.ends_with(format_id.as_str()) {
                        let sample = name[..name.len() - format_id.len() - 1].to_string();
                        if !sample.is_empty() && !inferred_samples.contains(&sample) {
                            inferred_samples.push(sample);
                        }
                    }
                }
                format_fields.push(name.to_string());
            }
            _ => {}
        }
    }

    // The reader's own sample list wins: a FORMAT column it renamed to avoid an
    // INFO id (`fmt_DP`) has the `{sample}_{key}` shape too, and would make
    // `fmt` a sample.
    let mut sample_names = vcf_schema
        .metadata()
        .get("bio.vcf.samples")
        .and_then(|json| serde_json::from_str::<Vec<String>>(json).ok())
        .filter(|names| !names.is_empty())
        .unwrap_or(inferred_samples);
    if sample_names.is_empty() && !format_fields.is_empty() {
        sample_names.push("SAMPLE".to_string());
    }

    let format_tags: Vec<String> = if let Some(tags) = nested_tags {
        tags
    } else if sample_names.len() <= 1 {
        // The FORMAT id, not the column name: the reader renames a FORMAT
        // column whose id an INFO field also uses (`fmt_DP`), and the key
        // written to the record is the id.
        format_fields
            .iter()
            .map(|name| {
                vcf_schema
                    .field_with_name(name)
                    .ok()
                    .and_then(|field| field.metadata().get("bio.vcf.field.format_id"))
                    .unwrap_or(name)
                    .clone()
            })
            .collect()
    } else {
        let mut tags = Vec::new();
        for name in &format_fields {
            if let Some(tag) = name.rsplit('_').next() {
                let tag_str = tag.to_string();
                if !tags.contains(&tag_str) {
                    tags.push(tag_str);
                }
            }
        }
        tags
    };

    InputVcfColumns {
        info_fields,
        format_fields,
        format_tags,
        sample_names,
    }
}

/// The columns the annotation output carries, in output order: the core VCF
/// columns, the input's INFO fields, `CSQ`, the per-sample FORMAT columns, and
/// — when the record layout is preserved — the carried key-order and raw INFO
/// columns.
///
/// Those columns go last, matching where the VCF reader puts them. They are not
/// INFO fields: the writer reads them for record reconstruction and never emits
/// them as columns on a line.
fn annotation_output_columns(
    core_vcf: &[&str],
    info_fields: &[String],
    format_fields: &[String],
    preserve_record_layout: bool,
) -> Vec<String> {
    let layout: &[&str] = if preserve_record_layout {
        &[
            VCF_INFO_KEYS_COLUMN,
            VCF_FORMAT_KEYS_COLUMN,
            VCF_RAW_INFO_COLUMN,
        ]
    } else {
        &[]
    };
    core_vcf
        .iter()
        .map(|name| (*name).to_string())
        .chain(info_fields.iter().cloned())
        .chain(std::iter::once("CSQ".to_string()))
        .chain(format_fields.iter().cloned())
        .chain(layout.iter().map(|name| (*name).to_string()))
        .collect()
}

/// Renders [`annotation_output_columns`] as a SQL select list.
fn annotation_select_list(names: &[String]) -> String {
    names
        .iter()
        .map(|name| {
            // CSQ is the annotation function's own output column, not one of
            // the input table's, and is quoted the way the function names it.
            if name == "CSQ" {
                format!("\"{name}\"")
            } else {
                format!("`{name}`")
            }
        })
        .collect::<Vec<_>>()
        .join(", ")
}

/// Drive the `threads>1` sharded-VCF-output path: build the annotation plan
/// directly (bypassing SQL) with a [`VcfShardContext`] so each fused worker
/// streams its own position-ordered VCF body shard into `shard_ctx.tempdir`,
/// then concatenate the shards in ascending id (= position) order into `writer`.
/// Returns the total number of body lines written.
#[allow(clippy::too_many_arguments)]
async fn drive_sharded_vcf_annotation(
    ctx: &SessionContext,
    vcf_table: &str,
    cache_source: &str,
    backend: &str,
    cache_metadata: CacheMetadata,
    options_json: String,
    vcf_schema: &Arc<datafusion::arrow::datatypes::Schema>,
    projection_names: &[String],
    shard_ctx: Arc<VcfShardContext>,
    pb: &ProgressBar,
    config: &AnnotateVcfConfig,
    total_input: usize,
) -> Result<()> {
    use crate::annotate_provider::AnnotateProvider;
    use crate::annotation_store::AnnotationBackend;
    use datafusion::physical_plan::ExecutionPlan;
    use futures::StreamExt;

    let backend_enum = AnnotationBackend::parse(backend)?;
    // Reuse AnnotateProvider::new + TableProvider::scan (crate-reachable, all
    // inputs derived from vcf_schema, not SQL) and inject the shard context.
    let provider = AnnotateProvider::new(
        Arc::new(ctx.clone()),
        vcf_table.to_string(),
        cache_source.to_string(),
        backend_enum,
        cache_metadata,
        Some(options_json),
        (**vcf_schema).clone(),
    )?
    .with_vcf_shard_ctx(Arc::clone(&shard_ctx))
    .with_plugin_cache_root(config.plugin_cache_root.clone());

    let full_schema = TableProvider::schema(&provider);
    let projection: Vec<usize> = projection_names
        .iter()
        .map(|name| full_schema.index_of(name).map_err(DataFusionError::from))
        .collect::<Result<_>>()?;

    let state = ctx.state();
    let plan = provider.scan(&state, Some(&projection), &[], None).await?;
    let partition_count = plan.properties().output_partitioning().partition_count();
    if partition_count != 1 {
        return Err(DataFusionError::Internal(format!(
            "sharded VCF output expects a single output partition, got {partition_count}; \
             threads>1 must not be combined with forks/contig_parallelism"
        )));
    }

    // Drive the plan to completion: the workers write their shards; this stream
    // yields no row batches. `?` propagates the first worker error (no concat).
    // Workers bump `shard_ctx.rows_done` as they annotate each window; a sibling
    // OS thread polls it so the progress bar / callback advance DURING annotation
    // rather than jumping only at concat. The poller uses `std::thread::sleep`
    // (not a tokio timer) so it works regardless of whether the caller's runtime
    // enabled the time driver.
    use std::sync::atomic::Ordering::Relaxed;
    let mut stream = plan.execute(0, ctx.task_ctx())?;
    let progress_started = Instant::now();
    let progress_trace = std::env::var_os("VEP_PROFILE").is_some();
    let mut last = 0usize;
    let mut report = |now: usize| {
        if now > last {
            let prev = last;
            last = now;
            pb.set_position(now as u64);
            if progress_trace {
                eprintln!(
                    "[VEP_PROGRESS] annotated {now}/{total_input} (+{}) at {:.1}s",
                    now - prev,
                    progress_started.elapsed().as_secs_f64(),
                );
            }
            if let Some(ref cb) = config.on_batch_written {
                cb(now - prev, now, total_input);
            }
        }
    };

    // The sharded stream yields no row batches — workers write shards directly
    // and bump `shard_ctx.rows_done` as they annotate. A dedicated OS thread
    // samples that counter every 150ms and forwards snapshots over a channel, so
    // the progress bar / callback advance DURING annotation. We AWAIT the stream
    // on the caller's runtime (instead of `block_in_place` + `block_on`, which
    // panics on a current-thread runtime), keeping the worker tasks driven on
    // whatever runtime spawned them. The poller uses `std::thread::sleep` (not a
    // tokio timer) and an unbounded `mpsc`, so it needs no time driver.
    let stop = Arc::new(std::sync::atomic::AtomicBool::new(false));
    let (tick_tx, mut tick_rx) = tokio::sync::mpsc::unbounded_channel::<usize>();
    let poller = {
        let stop = Arc::clone(&stop);
        let shard_ctx = Arc::clone(&shard_ctx);
        std::thread::spawn(move || {
            while !stop.load(Relaxed) {
                std::thread::sleep(std::time::Duration::from_millis(150));
                let _ = tick_tx.send(shard_ctx.rows_done.load(Relaxed));
            }
        })
    };

    let drive_result: Result<()> = loop {
        tokio::select! {
            item = stream.next() => match item {
                Some(batch) => {
                    if let Err(e) = batch {
                        break Err(e);
                    }
                }
                None => break Ok(()),
            },
            Some(now) = tick_rx.recv() => report(now),
        }
    };
    stop.store(true, Relaxed);
    let _ = poller.join();
    drive_result?;
    // Final flush: report any rows annotated since the poller's last tick.
    report(shard_ctx.rows_done.load(Relaxed));

    // Shard assembly no longer happens here: each contig's shard range is
    // published (annotate_provider) and concatenated by the dedicated assembler
    // thread spawned in `annotate_to_vcf`, concurrently with the next contig's
    // prepare + annotation. This function only drives annotation + progress.
    Ok(())
}

pub async fn annotate_to_vcf(
    input_vcf: &str,
    cache_source: &str,
    backend: &str,
    output_vcf: &str,
    config: &AnnotateVcfConfig,
) -> Result<usize> {
    if config.workers == 0 {
        return Err(DataFusionError::Plan(
            "annotate_to_vcf(): workers must be a positive integer".to_string(),
        ));
    }
    if config.target_partitions == 0 {
        return Err(DataFusionError::Plan(
            "annotate_to_vcf(): target_partitions must be a positive integer".to_string(),
        ));
    }
    if config.refseq || config.merged {
        return Err(DataFusionError::Plan(
            "annotate_to_vcf(): refseq and merged config fields are unsupported; cache source mode must come from cache schema metadata bio.vep.cache_source_type".to_string(),
        ));
    }
    // Parallel annotation (workers>1) splits the contig into N position-range
    // lookup partitions. That requires a bgzipped + tabix-indexed input so the
    // VCF scan yields contiguous, position-ordered partitions; an unindexed
    // input would force a round-robin repartition that scrambles output order.
    if config.workers > 1
        && !std::path::Path::new(&format!("{input_vcf}.tbi")).exists()
        && !std::path::Path::new(&format!("{input_vcf}.csi")).exists()
    {
        return Err(DataFusionError::Plan(format!(
            "annotate_to_vcf(): workers>1 requires a tabix-indexed input (`{input_vcf}.tbi` or `.csi`); \
             bgzip + tabix the VCF, or run with workers=1"
        )));
    }
    let cache_metadata = cache_metadata_from_cache_source(cache_source)?;
    let cache_source_type = cache_metadata.source_type;
    let concurrency_plan = VepConcurrencyPlan::from_config(config);
    if sink_profile_enabled() {
        eprintln!(
            "[VEP_PROFILE] concurrency_plan lookup_partitions={} workers={} lookup_target_partitions={} spawn_vcf_provider_open={}",
            concurrency_plan.lookup_partitions,
            config.workers,
            config.target_partitions,
            concurrency_plan.spawn_vcf_provider_open
        );
    }

    // 1. Create session and register VCF table.
    let session_config = datafusion::prelude::SessionConfig::new()
        .with_target_partitions(concurrency_plan.lookup_partitions);
    let ctx = SessionContext::new_with_config(session_config);
    crate::register_vep_functions(&ctx);

    let vcf_path = input_vcf.to_string();
    let carry_layout = config.preserve_record_layout;
    let open_provider = move |path: String| -> Result<VcfTableProvider> {
        let provider = VcfTableProvider::new(path, None, None, None, false)?;
        if carry_layout {
            provider.with_record_layout()
        } else {
            Ok(provider)
        }
    };
    let vcf_provider = if concurrency_plan.spawn_vcf_provider_open {
        tokio::task::spawn_blocking(move || open_provider(vcf_path))
            .await
            .map_err(|e| datafusion::common::DataFusionError::External(Box::new(e)))??
    } else {
        open_provider(vcf_path)?
    };

    let vcf_schema = vcf_provider.schema();
    ctx.register_table("__vep_vcf", Arc::new(vcf_provider))?;
    let vcf_table = "__vep_vcf";

    // 2. Classify columns from VCF schema metadata.
    let core_vcf = CORE_VCF_COLUMNS;
    let InputVcfColumns {
        mut info_fields,
        format_fields,
        format_tags: unique_format_tags,
        sample_names,
    } = classify_input_vcf_columns(&vcf_schema, &core_vcf);

    // 3. Count input rows (for progress bar and/or callback total).
    let need_count = config.show_progress || config.on_batch_written.is_some();
    let total_input: usize = if need_count {
        ctx.sql(&format!("SELECT COUNT(*) AS n FROM `{vcf_table}`"))
            .await?
            .collect()
            .await?[0]
            .column(0)
            .as_any()
            .downcast_ref::<datafusion::arrow::array::Int64Array>()
            .map(|a| a.value(0) as usize)
            .unwrap_or(0)
    } else {
        0
    };

    let pb = if config.show_progress {
        let pb = ProgressBar::new(total_input as u64);
        pb.set_style(
            ProgressStyle::with_template(
                "  {spinner:.green} {bar:40.cyan/blue} {pos}/{len} [{elapsed_precise}] (eta {eta})",
            )
            .unwrap()
            .progress_chars("##-"),
        );
        pb.enable_steady_tick(std::time::Duration::from_millis(200));
        pb
    } else {
        ProgressBar::hidden()
    };

    // 4. Build annotation SQL — only VCF-relevant columns + csq.
    //
    // The serial path SELECTs these columns and the sharded path projects the
    // annotation plan by them. They must name the same columns in the same
    // order, so both come from one list.
    let options_json = config.to_options_json_with_cache_format();
    let opts_clause = format!(", '{}'", options_json.replace('\'', "''"));
    let annotate_call = format!(
        "annotate_vep('{vcf_table}', '{}', '{}'{opts_clause})",
        cache_source.replace('\'', "''"),
        backend.replace('\'', "''"),
    );

    // An input that already carries CSQ has it replaced, as Ensembl VEP does
    // (`OutputFactory/VCF.pm`: the existing key is removed and the new one
    // appended). Its column is simply not asked for.
    info_fields.retain(|name| name != "CSQ");

    // The engine renames an input column whose name it uses itself, so the
    // columns are asked for by the names its schema gives them. Planning the
    // call is what builds that schema; nothing is executed.
    let planned = ctx.sql(&format!("SELECT * FROM {annotate_call}")).await?;
    validate_planned_cache_layout(planned.schema().as_arrow(), cache_metadata)?;
    let engine_names: std::collections::HashMap<String, String> = planned
        .schema()
        .fields()
        .iter()
        .filter(|field| field.metadata().contains_key(VEP_SOURCE_FIELD_NAME_KEY))
        .map(|field| (source_field_name(field).to_string(), field.name().clone()))
        .collect();
    let engine_name = |name: &String| engine_names.get(name).unwrap_or(name).clone();
    let projection_names = annotation_output_columns(
        &core_vcf,
        &info_fields.iter().map(engine_name).collect::<Vec<_>>(),
        &format_fields.iter().map(engine_name).collect::<Vec<_>>(),
        config.preserve_record_layout,
    );
    let select_list = annotation_select_list(&projection_names);
    let sql = format!("SELECT {select_list} FROM {annotate_call}");

    let mut vcf_info_fields = info_fields;
    vcf_info_fields.push("CSQ".to_string());

    // 5. Build output schema with merged metadata for VCF header.
    let df = ctx.sql(&sql).await?;
    let df_schema = df.schema();
    validate_planned_cache_layout(df_schema.as_arrow(), cache_metadata)?;
    let csq_description = csq_header_description(config, cache_metadata)?;
    let output_fields: Vec<datafusion::arrow::datatypes::Field> = df_schema
        .fields()
        .iter()
        .zip(writer_field_names(df_schema.fields()))
        .map(|(df_field, name)| {
            // The writer sees the names `restore_input_columns` gives each
            // batch; the input's declaration is found under its input name.
            let name = name.as_str();
            let source = source_field_name(df_field);
            let arrow_field = datafusion::arrow::datatypes::Field::new(
                name,
                df_field.data_type().clone(),
                df_field.is_nullable(),
            );
            // CSQ first: an input that already declared CSQ must not lend its
            // description to the field this run writes.
            if name == "CSQ" {
                let mut meta = std::collections::HashMap::new();
                meta.insert("bio.vcf.field.field_type".to_string(), "INFO".to_string());
                meta.insert(
                    "bio.vcf.field.description".to_string(),
                    csq_description.clone(),
                );
                meta.insert("bio.vcf.field.number".to_string(), ".".to_string());
                meta.insert("bio.vcf.field.type".to_string(), "String".to_string());
                arrow_field.with_metadata(meta)
            } else if let Ok(input_field) = vcf_schema.field_with_name(source) {
                let mut merged_metadata = input_field.metadata().clone();
                for (k, v) in arrow_field.metadata() {
                    merged_metadata.insert(k.clone(), v.clone());
                }
                arrow_field.with_metadata(merged_metadata)
            } else {
                arrow_field
            }
        })
        .collect();

    // Append this run's provenance to the captured source header, so the writer
    // emits it verbatim after the input's own lines and before the CSQ
    // declaration. Any provenance from an earlier annotation is stripped first:
    // it describes a CSQ field that is being replaced. Ensembl VEP does the same
    // with its own `##VEP` lines (OutputFactory/VCF.pm).
    let mut write_metadata = vcf_schema.metadata().clone();
    if let Some(raw_json) = write_metadata.get(VCF_HEADER_RAW_LINES_KEY)
        && let Ok(existing) = serde_json::from_str::<Vec<String>>(raw_json)
    {
        let lines = annotation_header_lines_for(
            existing,
            input_vcf,
            cache_source,
            Some(output_vcf),
            config,
            cache_source_type,
        )?;
        if let Ok(json) = serde_json::to_string(&lines) {
            write_metadata.insert(VCF_HEADER_RAW_LINES_KEY.to_string(), json);
        }
    }

    let write_schema = Arc::new(
        datafusion::arrow::datatypes::Schema::new(output_fields).with_metadata(write_metadata),
    );
    // The records are written under the header's version, which decides what
    // an INFO value has to escape.
    let file_format: Arc<str> = header_file_format(&write_schema).into();

    // 6. Stream annotated batches to VCF file.
    let output_path = Path::new(output_vcf);

    let coordinate_zero_based = vcf_schema
        .metadata()
        .get("bio.coordinate_system_zero_based")
        .is_some_and(|v| v == "true");

    let mut total_rows = 0;
    let mut sink_profile = sink_profile_enabled().then(VcfSinkProfile::default);

    if config.workers > 1 {
        // Sharded VCF output: bypass the SQL/DataFrame execution and drive the
        // annotation plan directly with a VcfShardContext, so each fused worker
        // streams its own position-ordered VCF body shard. A dedicated assembler
        // thread concatenates each contig's shards the instant that contig
        // finishes — concurrently with the next contig's prepare + annotation —
        // then atomically renames the temp output into place.
        let tempdir = VcfBodyTempDir::new()?;
        // Temp assembly path in the SAME directory as the output (so the final
        // rename is atomic on one filesystem).
        let mut temp_os = output_path.as_os_str().to_owned();
        temp_os.push(".part");
        let temp_output = PathBuf::from(temp_os);

        let (contig_done_tx, contig_done_rx) = std::sync::mpsc::channel::<ContigShardRange>();
        // bgzf output → parallel per-worker bgzf shards + raw block concat;
        // plain/gzip → plain text shards + re-copy/compress at the assembler.
        let shard_compression = if config.compression == VcfCompressionType::Bgzf {
            VcfCompressionType::Bgzf
        } else {
            VcfCompressionType::Plain
        };

        // Spawn the assembler (owns the output writer); its mode matches the
        // output compression. Header is written BEFORE the field vecs are moved
        // into the shard context.
        // Set to true only if annotation completes successfully; the assembler
        // reads it after the channel closes and finalizes (finish + atomic rename)
        // ONLY when true. On a mid-run error the assembler discards its partial
        // temp file instead of renaming a truncated-but-valid-looking VCF into the
        // output path.
        let finalize = Arc::new(std::sync::atomic::AtomicBool::new(false));
        let assembler = if config.compression == VcfCompressionType::Bgzf {
            // Pre-compress the header into bgzf blocks (strip its EOF); the raw
            // assembler writes those, then the already-compressed shards.
            let header_tmp = tempdir.path().join("header.bgz");
            let mut hw = VcfLocalWriter::with_compression(&header_tmp, VcfCompressionType::Bgzf)?;
            hw.write_header(
                &write_schema,
                &vcf_info_fields,
                &unique_format_tags,
                &sample_names,
            )?;
            hw.finish()?;
            let header_blocks = bgzf_blocks_no_eof(&header_tmp)?;
            let _ = std::fs::remove_file(&header_tmp);
            run_assembler_thread_bgzf(
                temp_output.clone(),
                output_path.to_path_buf(),
                tempdir.path().to_path_buf(),
                header_blocks,
                contig_done_rx,
                Arc::clone(&finalize),
            )
        } else {
            // Plain/Gzip: write the header to the temp writer; the assembler
            // owns it, appends shard bodies, finishes, and renames.
            let mut writer = VcfLocalWriter::with_compression(&temp_output, config.compression)?;
            writer.write_header(
                &write_schema,
                &vcf_info_fields,
                &unique_format_tags,
                &sample_names,
            )?;
            run_assembler_thread(
                writer,
                output_path.to_path_buf(),
                temp_output.clone(),
                tempdir.path().to_path_buf(),
                contig_done_rx,
                Arc::clone(&finalize),
            )
        };

        let shard_ctx = Arc::new(VcfShardContext {
            vcf_info_fields: Arc::new(vcf_info_fields),
            unique_format_tags: Arc::new(unique_format_tags),
            sample_names: Arc::new(sample_names),
            coordinate_zero_based,
            file_format: Arc::clone(&file_format),
            shard_compression,
            tempdir: tempdir.path().to_path_buf(),
            rows_done: Arc::new(std::sync::atomic::AtomicUsize::new(0)),
            contig_done_tx,
        });
        let drive_result = drive_sharded_vcf_annotation(
            &ctx,
            vcf_table,
            cache_source,
            backend,
            cache_metadata,
            options_json.clone(),
            &vcf_schema,
            &projection_names,
            Arc::clone(&shard_ctx),
            &pb,
            config,
            total_input,
        )
        .await;
        // Signal the assembler whether to finalize BEFORE closing the channel, so
        // a mid-run error never renames a partial file into the output path.
        if drive_result.is_ok() {
            finalize.store(true, std::sync::atomic::Ordering::Release);
        }
        // Drop the last sender (the one held on shard_ctx) so the assembler sees
        // the channel close. Any per-contig senders were already sent-and-dropped
        // by the stream.
        drop(shard_ctx);
        // ALWAYS join the assembler (even on error) so the thread is never detached
        // and its cleanup/result is observed. Propagate the drive error first (the
        // assembler has already discarded its partial temp on failure), then any
        // assembler error.
        let assembled = assembler
            .join()
            .map_err(|_| DataFusionError::Execution("assembler thread panicked".to_string()))?;
        drive_result?;
        total_rows = assembled?;
        // tempdir (and any leftover shard files) removed on drop here.
        drop(tempdir);
    } else {
        let mut writer = VcfLocalWriter::with_compression(output_path, config.compression)?;
        writer.write_header(
            &write_schema,
            &vcf_info_fields,
            &unique_format_tags,
            &sample_names,
        )?;
        use futures::StreamExt;
        let mut stream = df.execute_stream().await?;
        let mut next_serial_batch_id = 0usize;
        loop {
            let stream_started = Instant::now();
            let next_batch = stream.next().await;
            let stream_elapsed = stream_started.elapsed();
            if let Some(profile) = sink_profile.as_mut() {
                profile.stream_next += stream_elapsed;
            }
            let Some(batch_result) = next_batch else {
                break;
            };
            let batch = batch_result?;
            let input_rows = batch.num_rows();
            let batch_id = next_serial_batch_id;
            next_serial_batch_id += 1;
            pipeline_trace::emit(
                "vcf_stream",
                "batch_ready",
                &[
                    ("batch_id", TraceValue::Usize(batch_id)),
                    ("rows", TraceValue::Usize(input_rows)),
                    ("stream_wait", TraceValue::Duration(stream_elapsed)),
                ],
            );
            let lines_started = Instant::now();
            pipeline_trace::emit(
                "vcf_format",
                "start",
                &[
                    ("batch_id", TraceValue::Usize(batch_id)),
                    ("rows", TraceValue::Usize(input_rows)),
                ],
            );
            let batch = restore_input_columns(batch)?;
            let lines = batch_to_vcf_lines_for_file_format(
                &batch,
                &vcf_info_fields,
                &unique_format_tags,
                &sample_names,
                coordinate_zero_based,
                &file_format,
            )?;
            let format_elapsed = lines_started.elapsed();
            pipeline_trace::emit(
                "vcf_format",
                "done",
                &[
                    ("batch_id", TraceValue::Usize(batch_id)),
                    ("rows", TraceValue::Usize(input_rows)),
                    ("lines", TraceValue::Usize(lines.len())),
                    ("elapsed", TraceValue::Duration(format_elapsed)),
                ],
            );
            if let Some(profile) = sink_profile.as_mut() {
                profile.batch_to_lines += format_elapsed;
                profile.batches += 1;
                profile.rows += input_rows;
                profile.lines += lines.len();
            }
            // The formatter owns every output line; the Arrow batch is no
            // longer needed while assembling/writing the contiguous body.
            drop(batch);
            let line_count = lines.len();
            total_rows += line_count;
            let write_started = Instant::now();
            // Match the existing multi-worker sink: write one ordered chunk
            // per batch instead of dispatching every record through an 8KiB
            // buffer. Include chunk assembly in the write-phase measurement.
            let (bytes, _) = vcf_lines_to_body_chunk(lines);
            write_vcf_body_chunk(&mut writer, &bytes)?;
            let write_elapsed = write_started.elapsed();
            pipeline_trace::emit(
                "vcf_write",
                "done",
                &[
                    ("batch_id", TraceValue::Usize(batch_id)),
                    ("rows", TraceValue::Usize(input_rows)),
                    ("lines", TraceValue::Usize(line_count)),
                    ("elapsed", TraceValue::Duration(write_elapsed)),
                ],
            );
            if let Some(profile) = sink_profile.as_mut() {
                profile.write_records += write_elapsed;
                profile.body_chunk_bytes += bytes.len();
            }
            pb.inc(line_count as u64);
            if let Some(ref cb) = config.on_batch_written {
                cb(line_count, total_rows, total_input);
            }
        }
        let finish_started = Instant::now();
        writer.finish()?;
        if let Some(profile) = sink_profile.as_mut() {
            profile.writer_finish += finish_started.elapsed();
        }
    }

    pb.finish_and_clear();
    if let Some(profile) = sink_profile {
        eprintln!("{}", profile.summary_line());
    }

    Ok(total_rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reference_policy_headers_keep_reference_fields_independent_of_source() {
        for source_type in [
            CacheSourceType::Ensembl,
            CacheSourceType::RefSeq,
            CacheSourceType::Merged,
        ] {
            for bam_edited in [None, Some(false), Some(true)] {
                for everything in [false, true] {
                    let metadata = CacheMetadata {
                        source_type,
                        bam_edited,
                    };
                    let mut config = AnnotateVcfConfig {
                        everything,
                        ..Default::default()
                    };
                    let description = csq_header_description(&config, metadata).unwrap();
                    let fields = description
                        .split("Format: ")
                        .nth(1)
                        .unwrap()
                        .split('|')
                        .collect::<Vec<_>>();
                    let refs = bam_edited.unwrap_or(source_type != CacheSourceType::Ensembl);
                    assert_eq!(fields.contains(&"GIVEN_REF"), refs);
                    assert_eq!(fields.contains(&"USED_REF"), refs);
                    assert_eq!(fields.contains(&"BAM_EDIT"), refs);
                    config.fields = Some(vec!["USED_REF".into(), "Feature".into()]);
                    match csq_header_description(&config, metadata) {
                        Ok(header) => {
                            assert!(refs);
                            assert!(header.ends_with("Format: USED_REF|Feature"));
                        }
                        Err(error) => {
                            assert!(!refs);
                            assert!(error.to_string().contains("unknown CSQ field 'USED_REF'"));
                        }
                    }
                }
            }
        }
    }

    const TWO_SAMPLE_VCF: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=chr1,length=1000>\n\
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
chr1\t100\t.\tA\tG\t50\tPASS\tAF=0.5\tGT:DP\t0|1:10\t1/1:20\n\
chr1\t200\t.\tC\tT\t60\tPASS\tAF=0.25\tGT:DP\t0/0:5\t0/1:7\n";

    fn format_field(name: &str, format_id: &str) -> datafusion::arrow::datatypes::Field {
        use datafusion::arrow::datatypes::{DataType, Field};
        Field::new(name, DataType::Utf8, true).with_metadata(std::collections::HashMap::from([
            ("bio.vcf.field.field_type".to_string(), "FORMAT".to_string()),
            ("bio.vcf.field.format_id".to_string(), format_id.to_string()),
        ]))
    }

    fn info_field(
        name: &str,
        data_type: datafusion::arrow::datatypes::DataType,
    ) -> datafusion::arrow::datatypes::Field {
        datafusion::arrow::datatypes::Field::new(name, data_type, true).with_metadata(
            std::collections::HashMap::from([(
                "bio.vcf.field.field_type".to_string(),
                "INFO".to_string(),
            )]),
        )
    }

    fn samples_metadata(names: &[&str]) -> std::collections::HashMap<String, String> {
        std::collections::HashMap::from([(
            "bio.vcf.samples".to_string(),
            serde_json::to_string(names).unwrap(),
        )])
    }

    #[test]
    fn single_sample_input_keeps_flat_format_columns() {
        use datafusion::arrow::datatypes::{DataType, Schema};
        let schema = Schema::new(vec![
            info_field("AF", DataType::Float32),
            format_field("GT", "GT"),
            format_field("fmt_DP", "DP"),
        ])
        .with_metadata(samples_metadata(&["HG002"]));

        assert_eq!(
            classify_input_vcf_columns(&schema, &CORE_VCF_COLUMNS),
            InputVcfColumns {
                info_fields: vec!["AF".into()],
                format_fields: vec!["GT".into(), "fmt_DP".into()],
                format_tags: vec!["GT".into(), "DP".into()],
                sample_names: vec!["HG002".into()],
            }
        );
    }

    #[test]
    fn multisample_input_projects_the_genotypes_struct() {
        use datafusion::arrow::datatypes::{DataType, Field, Fields, Schema};
        let list = |item: DataType| DataType::List(Arc::new(Field::new("item", item, true)));
        let genotypes = Field::new(
            "genotypes",
            DataType::Struct(Fields::from(vec![
                Field::new("GT", list(DataType::Utf8), true),
                Field::new("DP", list(DataType::Int32), true),
            ])),
            true,
        );
        let schema = Schema::new(vec![info_field("AF", DataType::Float32), genotypes])
            .with_metadata(samples_metadata(&["S1", "S2"]));

        assert_eq!(
            classify_input_vcf_columns(&schema, &CORE_VCF_COLUMNS),
            InputVcfColumns {
                info_fields: vec!["AF".into()],
                format_fields: vec!["genotypes".into()],
                format_tags: vec!["GT".into(), "DP".into()],
                sample_names: vec!["S1".into(), "S2".into()],
            }
        );
    }

    #[test]
    fn an_info_field_called_genotypes_stays_an_info_field() {
        use datafusion::arrow::datatypes::{DataType, Schema};
        let schema = Schema::new(vec![info_field("genotypes", DataType::Utf8)]);

        assert_eq!(
            classify_input_vcf_columns(&schema, &CORE_VCF_COLUMNS),
            InputVcfColumns {
                info_fields: vec!["genotypes".into()],
                format_fields: vec![],
                format_tags: vec![],
                sample_names: vec![],
            }
        );
    }

    const ONE_SAMPLE_SHARED_DP_VCF: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=chr1,length=1000>\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n\
chr1\t100\t.\tA\tG\t50\tPASS\tDP=30\tGT:DP\t0|1:10\n";

    /// Reads `vcf_text` with the reader the sink uses, then classifies and
    /// serializes its records the way the sink does (with a stand-in `CSQ`).
    async fn serialize_like_the_sink(
        vcf_text: &str,
        carry_layout: bool,
    ) -> (InputVcfColumns, Vec<String>) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("input.vcf");
        std::fs::write(&path, vcf_text).unwrap();
        let provider =
            VcfTableProvider::new(path.to_str().unwrap().to_string(), None, None, None, false)
                .unwrap();
        let provider = if carry_layout {
            provider.with_record_layout().unwrap()
        } else {
            provider
        };
        let schema = provider.schema();
        let columns = classify_input_vcf_columns(&schema, &CORE_VCF_COLUMNS);

        let ctx = SessionContext::new();
        ctx.register_table("v", Arc::new(provider)).unwrap();
        let batches = ctx
            .sql("SELECT *, 'x' AS \"CSQ\" FROM v")
            .await
            .unwrap()
            .collect()
            .await
            .unwrap();
        let zero_based = schema
            .metadata()
            .get("bio.coordinate_system_zero_based")
            .is_some_and(|v| v == "true");
        let mut info = columns.info_fields.clone();
        info.push("CSQ".to_string());
        let lines = batches
            .iter()
            .flat_map(|batch| {
                batch_to_vcf_lines_for_file_format(
                    batch,
                    &info,
                    &columns.format_tags,
                    &columns.sample_names,
                    zero_based,
                    "VCFv4.2",
                )
                .unwrap()
            })
            .map(|record| record.line)
            .collect();
        (columns, lines)
    }

    /// The FORMAT column and every sample column of each output line, compared
    /// with the input's.
    fn assert_sample_columns_kept(vcf_text: &str, lines: &[String], context: &str) {
        let expected: Vec<&str> = vcf_text
            .lines()
            .filter(|line| !line.starts_with('#'))
            .collect();
        assert_eq!(lines.len(), expected.len(), "{context}");
        for (line, input) in lines.iter().zip(&expected) {
            let out: Vec<&str> = line.split('\t').collect();
            let inp: Vec<&str> = input.split('\t').collect();
            assert_eq!(out.len(), inp.len(), "{context}: {line}");
            assert_eq!(out[8..], inp[8..], "{context}: {line}");
        }
    }

    #[tokio::test]
    async fn multisample_records_keep_their_sample_columns() {
        for carry_layout in [false, true] {
            let (columns, lines) = serialize_like_the_sink(TWO_SAMPLE_VCF, carry_layout).await;
            assert_eq!(columns.format_fields, vec!["genotypes".to_string()]);
            assert_eq!(
                columns.format_tags,
                vec!["GT".to_string(), "DP".to_string()]
            );
            assert_eq!(
                columns.sample_names,
                vec!["S1".to_string(), "S2".to_string()]
            );
            assert_sample_columns_kept(
                TWO_SAMPLE_VCF,
                &lines,
                &format!("carry_layout={carry_layout}"),
            );
        }
    }

    /// The reader renames FORMAT `DP` to `fmt_DP` when INFO declares `DP` too;
    /// that column name must not become the sample's name.
    #[tokio::test]
    async fn a_renamed_format_column_does_not_rename_the_sample() {
        for carry_layout in [false, true] {
            let (columns, lines) =
                serialize_like_the_sink(ONE_SAMPLE_SHARED_DP_VCF, carry_layout).await;
            assert_eq!(columns.sample_names, vec!["HG002".to_string()]);
            assert_eq!(
                columns.format_tags,
                vec!["GT".to_string(), "DP".to_string()]
            );
            assert_sample_columns_kept(
                ONE_SAMPLE_SHARED_DP_VCF,
                &lines,
                &format!("carry_layout={carry_layout}"),
            );
        }
    }

    fn restore_fixture(info_keys: Vec<Option<&str>>) -> RecordBatch {
        use datafusion::arrow::array::{Float32Array, StringArray};
        use datafusion::arrow::datatypes::{DataType, Field, Schema};
        use std::collections::HashMap;

        let renamed =
            Field::new("INFO_AF", DataType::Float32, true).with_metadata(HashMap::from([
                ("bio.vcf.field.field_type".to_string(), "INFO".to_string()),
                (VEP_SOURCE_FIELD_NAME_KEY.to_string(), "AF".to_string()),
            ]));
        let rows = info_keys.len();
        RecordBatch::try_new(
            Arc::new(Schema::new(vec![
                Field::new("chrom", DataType::Utf8, false),
                renamed,
                Field::new("CSQ", DataType::Utf8, true),
                Field::new(VCF_INFO_KEYS_COLUMN, DataType::Utf8, true),
                Field::new(VCF_RAW_INFO_COLUMN, DataType::Utf8, true),
            ])),
            vec![
                Arc::new(StringArray::from(vec!["chr1"; rows])),
                Arc::new(Float32Array::from(vec![0.5; rows])),
                Arc::new(StringArray::from(vec!["G|missense_variant"; rows])),
                Arc::new(StringArray::from(info_keys)),
                Arc::new(StringArray::from(vec![Some("CLNVI=5271%2B80"); rows])),
            ],
        )
        .unwrap()
    }

    #[test]
    fn a_renamed_input_column_reaches_the_writer_under_its_own_name() {
        let batch = restore_input_columns(restore_fixture(vec![Some("DP;AF")])).unwrap();
        let schema = batch.schema();

        let names: Vec<&str> = schema.fields().iter().map(|f| f.name().as_str()).collect();
        assert_eq!(
            names,
            [
                "chrom",
                "AF",
                "CSQ",
                VCF_INFO_KEYS_COLUMN,
                VCF_RAW_INFO_COLUMN
            ]
        );
        let restored = schema.field_with_name("AF").unwrap();
        assert_eq!(restored.metadata()["bio.vcf.field.field_type"], "INFO");
        assert!(!restored.metadata().contains_key(VEP_SOURCE_FIELD_NAME_KEY));
    }

    /// Ensembl VEP removes an existing CSQ key and appends its own last, so the
    /// old key must not keep its place in the carried order.
    #[test]
    fn an_input_csq_key_leaves_the_carried_order() {
        use datafusion::arrow::array::StringArray;

        let batch = restore_input_columns(restore_fixture(vec![
            Some("DP;CSQ;AF"),
            Some("CSQ"),
            Some("myCSQ;DP"),
            None,
        ]))
        .unwrap();
        let keys = batch
            .column(3)
            .as_any()
            .downcast_ref::<StringArray>()
            .unwrap();
        let keys: Vec<Option<&str>> = keys.iter().collect();
        assert_eq!(keys, [Some("DP;AF"), Some(""), Some("myCSQ;DP"), None]);
    }

    /// An input FORMAT field called CSQ is carried as `fmt_CSQ`, and the
    /// projection also holds the engine's CSQ: restoring the name would put two
    /// CSQ columns in one batch.
    #[test]
    fn a_format_field_named_csq_keeps_its_alias_beside_the_engines_csq() {
        use datafusion::arrow::array::StringArray;
        use datafusion::arrow::datatypes::{DataType, Field, Schema};
        use std::collections::HashMap;

        let format_csq =
            Field::new("fmt_CSQ", DataType::Utf8, true).with_metadata(HashMap::from([
                ("bio.vcf.field.field_type".to_string(), "FORMAT".to_string()),
                ("bio.vcf.field.format_id".to_string(), "CSQ".to_string()),
                (VEP_SOURCE_FIELD_NAME_KEY.to_string(), "CSQ".to_string()),
            ]));
        let batch = RecordBatch::try_new(
            Arc::new(Schema::new(vec![
                Field::new("chrom", DataType::Utf8, false),
                Field::new("CSQ", DataType::Utf8, true),
                format_csq,
            ])),
            vec![
                Arc::new(StringArray::from(vec!["chr1"])),
                Arc::new(StringArray::from(vec!["G|missense_variant"])),
                Arc::new(StringArray::from(vec!["sample-value"])),
            ],
        )
        .unwrap();

        let restored = restore_input_columns(batch).unwrap();
        let schema = restored.schema();
        let names: Vec<&str> = schema.fields().iter().map(|f| f.name().as_str()).collect();
        assert_eq!(names, ["chrom", "CSQ", "fmt_CSQ"]);
        assert_eq!(schema.field(2).metadata()["bio.vcf.field.format_id"], "CSQ");
    }

    /// With no carried record layout the writer falls back to the header's
    /// FORMAT order, which need not start with GT (GIAB HG002 declares DP
    /// first). VCF 4.x requires GT first when it is present.
    #[test]
    fn the_body_formatter_writes_gt_first_when_the_layout_is_not_carried() {
        use datafusion::arrow::array::{Float64Array, Int32Array, StringArray, UInt32Array};
        use datafusion::arrow::datatypes::{DataType, Field, Schema};

        let batch = RecordBatch::try_new(
            Arc::new(Schema::new(vec![
                Field::new("chrom", DataType::Utf8, false),
                Field::new("start", DataType::UInt32, false),
                Field::new("end", DataType::UInt32, false),
                Field::new("id", DataType::Utf8, true),
                Field::new("ref", DataType::Utf8, false),
                Field::new("alt", DataType::Utf8, false),
                Field::new("qual", DataType::Float64, true),
                Field::new("filter", DataType::Utf8, true),
                Field::new("DP", DataType::Int32, true),
                Field::new("GT", DataType::Utf8, true),
            ])),
            vec![
                Arc::new(StringArray::from(vec!["chr1"])),
                Arc::new(UInt32Array::from(vec![99u32])),
                Arc::new(UInt32Array::from(vec![100u32])),
                Arc::new(StringArray::from(vec![None::<&str>])),
                Arc::new(StringArray::from(vec!["A"])),
                Arc::new(StringArray::from(vec!["G"])),
                Arc::new(Float64Array::from(vec![Some(30.0)])),
                Arc::new(StringArray::from(vec![Some("PASS")])),
                Arc::new(Int32Array::from(vec![Some(25)])),
                Arc::new(StringArray::from(vec![Some("0/1")])),
            ],
        )
        .unwrap();

        // The layout is "not carried" because the batch has no layout columns;
        // the flag below only says that `start` is zero-based.
        let coordinate_zero_based = true;
        let formatted = format_vcf_body_chunk(
            0,
            batch,
            Arc::new(Vec::new()),
            Arc::new(vec!["DP".to_string(), "GT".to_string()]),
            Arc::new(vec!["SAMPLE1".to_string()]),
            coordinate_zero_based,
            "VCFv4.2",
        )
        .unwrap();
        let body = String::from_utf8(formatted.bytes).unwrap();
        assert!(body.contains("\tGT:DP\t0/1:25"), "got: {body}");
    }

    /// The reader hands out percent-decoded INFO values; the writer must encode
    /// them again, but leave CSQ — already escaped by the VEP rules, with `,`
    /// between its blocks — exactly as the engine built it
    /// (biodatageeks/vepyr#207). Under ClinVar's `VCFv4.1`, which allows no
    /// whitespace in INFO, the space goes back as `%20` too.
    #[test]
    fn the_body_formatter_encodes_input_info_and_writes_csq_verbatim() {
        use datafusion::arrow::array::{
            Float64Array, ListBuilder, StringArray, StringBuilder, UInt32Array,
        };
        use datafusion::arrow::datatypes::{DataType, Field, Schema};

        let mut clndn = ListBuilder::new(StringBuilder::new());
        clndn.values().append_value("Lung_disease;");
        clndn.values().append_value("a,b");
        clndn.append(true);
        let csq = "T|synonymous_variant|p.Ala125%3D,T|intron_variant|";
        let csq_field = Field::new("CSQ", DataType::Utf8, true).with_metadata(
            std::collections::HashMap::from([(
                datafusion_bio_format_core::metadata::VCF_FIELD_NUMBER_KEY.to_string(),
                ".".to_string(),
            )]),
        );
        let batch = RecordBatch::try_new(
            Arc::new(Schema::new(vec![
                Field::new("chrom", DataType::Utf8, false),
                Field::new("start", DataType::UInt32, false),
                Field::new("end", DataType::UInt32, false),
                Field::new("id", DataType::Utf8, true),
                Field::new("ref", DataType::Utf8, false),
                Field::new("alt", DataType::Utf8, false),
                Field::new("qual", DataType::Float64, true),
                Field::new("filter", DataType::Utf8, true),
                Field::new(
                    "CLNDN",
                    DataType::List(Arc::new(Field::new("item", DataType::Utf8, true))),
                    true,
                ),
                Field::new("CLNVI", DataType::Utf8, true),
                csq_field,
            ])),
            vec![
                Arc::new(StringArray::from(vec!["chr13"])),
                Arc::new(UInt32Array::from(vec![99u32])),
                Arc::new(UInt32Array::from(vec![100u32])),
                Arc::new(StringArray::from(vec![Some("51220")])),
                Arc::new(StringArray::from(vec!["A"])),
                Arc::new(StringArray::from(vec!["G"])),
                Arc::new(Float64Array::from(vec![None::<f64>])),
                Arc::new(StringArray::from(vec![Some(".")])),
                Arc::new(clndn.finish()),
                Arc::new(StringArray::from(vec![Some("BIC:base_change=ins A")])),
                Arc::new(StringArray::from(vec![Some(csq)])),
            ],
        )
        .unwrap();

        let formatted = format_vcf_body_chunk(
            0,
            batch,
            Arc::new(vec!["CLNDN".into(), "CLNVI".into(), "CSQ".into()]),
            Arc::new(Vec::new()),
            Arc::new(Vec::new()),
            true,
            "VCFv4.1",
        )
        .unwrap();
        let body = String::from_utf8(formatted.bytes).unwrap();
        let info = body.split('\t').nth(7).unwrap().trim_end();
        assert_eq!(
            info,
            format!("CLNDN=Lung_disease%3B,a%2Cb;CLNVI=BIC:base_change%3Dins%20A;CSQ={csq}")
        );
    }

    #[test]
    fn the_inputs_csq_declaration_is_recognised_in_any_case() {
        assert!(is_input_csq_declaration(
            "##INFO=<ID=CSQ,Number=.,Type=String>"
        ));
        assert!(is_input_csq_declaration(
            "##info=<id=csq,Number=.,Type=String>"
        ));
        assert!(!is_input_csq_declaration("##INFO=<ID=myCSQ,Number=1>"));
        assert!(!is_input_csq_declaration("##FORMAT=<ID=CSQ,Number=1>"));
        assert!(!is_input_csq_declaration("##INFO"));
    }

    #[test]
    fn a_batch_with_nothing_to_restore_is_returned_as_is() {
        use datafusion::arrow::array::StringArray;
        use datafusion::arrow::datatypes::{DataType, Field, Schema};

        let batch = RecordBatch::try_new(
            Arc::new(Schema::new(vec![
                Field::new("chrom", DataType::Utf8, false),
                Field::new(VCF_INFO_KEYS_COLUMN, DataType::Utf8, true),
            ])),
            vec![
                Arc::new(StringArray::from(vec!["chr1"])),
                Arc::new(StringArray::from(vec![Some("DP;platforms")])),
            ],
        )
        .unwrap();
        let restored = restore_input_columns(batch.clone()).unwrap();
        assert!(Arc::ptr_eq(&restored.schema(), &batch.schema()));
        assert!(Arc::ptr_eq(restored.column(1), batch.column(1)));
    }

    #[test]
    fn the_inputs_csq_declaration_is_dropped_from_the_header() {
        let existing = vec![
            "##fileformat=VCFv4.2".to_string(),
            "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"old. Format: Allele\">".to_string(),
            "##INFO=<ID=CSQ_EXTRA,Number=1,Type=String,Description=\"not ours\">".to_string(),
            "##INFO=<ID=AF,Number=A,Type=Float,Description=\"cohort\">".to_string(),
        ];
        let merged = merge_annotation_header_lines(existing, &[], &[], vec![]);
        assert_eq!(
            merged,
            vec![
                "##fileformat=VCFv4.2",
                "##INFO=<ID=CSQ_EXTRA,Number=1,Type=String,Description=\"not ours\">",
                "##INFO=<ID=AF,Number=A,Type=Float,Description=\"cohort\">",
            ]
        );
    }
    use std::pin::Pin;
    use std::task::{Context, Poll};

    // bgzf is a stream of concatenated gzip members; flate2's MultiGzDecoder
    // decodes it without needing an external bgzip binary.
    fn gunzip_to_string(path: &Path) -> String {
        use std::io::Read;
        let f = std::fs::File::open(path).unwrap();
        let mut d = flate2::read::MultiGzDecoder::new(f);
        let mut s = String::new();
        d.read_to_string(&mut s).unwrap();
        s
    }

    fn unique_dir(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("{tag}_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn contig_shard_range_is_contiguous_and_sums() {
        let a = ContigShardRange {
            first_shard_id: 0,
            end_shard_id: 3,
            output_lines: 10,
        };
        let b = ContigShardRange {
            first_shard_id: 3,
            end_shard_id: 5,
            output_lines: 4,
        };
        assert_eq!(a.end_shard_id, b.first_shard_id); // contiguous, no gaps/overlap
        assert_eq!(a.output_lines + b.output_lines, 14);
    }

    #[test]
    fn assembler_plain_appends_ranges_in_order_and_counts_lines() {
        use std::io::Write;
        let dir = unique_dir("asm_plain");
        for (id, body) in [(0usize, "a\nb\n"), (1, "c\n"), (2, "d\ne\nf\n")] {
            let mut f =
                std::fs::File::create(dir.join(format!("partition_{id:04}.vcf.body"))).unwrap();
            f.write_all(body.as_bytes()).unwrap();
        }
        let out = dir.join("out.vcf");
        let tmp = dir.join("out.vcf.part");
        let writer = VcfLocalWriter::with_compression(&tmp, VcfCompressionType::Plain).unwrap();
        let (tx, rx) = std::sync::mpsc::channel();
        let h = run_assembler_thread(
            writer,
            out.clone(),
            tmp,
            dir.clone(),
            rx,
            Arc::new(std::sync::atomic::AtomicBool::new(true)),
        );
        tx.send(ContigShardRange {
            first_shard_id: 0,
            end_shard_id: 2,
            output_lines: 3,
        })
        .unwrap();
        tx.send(ContigShardRange {
            first_shard_id: 2,
            end_shard_id: 3,
            output_lines: 3,
        })
        .unwrap();
        drop(tx);
        let total = h.join().unwrap().unwrap();
        assert_eq!(total, 6);
        assert_eq!(std::fs::read_to_string(&out).unwrap(), "a\nb\nc\nd\ne\nf\n");
        assert!(
            !dir.join("partition_0000.vcf.body").exists(),
            "shards removed after copy"
        );
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn shard_writer_bgzf_empty_shard_is_decodable() {
        let dir = unique_dir("shard_bgzf");
        let path = dir.join("partition_0000.vcf.body");
        let w = VcfBodyShardWriter::create(
            &path,
            Arc::new(vec![]),
            Arc::new(vec![]),
            Arc::new(vec![]),
            false,
            Arc::from("VCFv4.2"),
            VcfCompressionType::Bgzf,
        )
        .unwrap();
        let lines = w.lines;
        w.finish().unwrap(); // flushes bgzf blocks + EOF
        assert_eq!(lines, 0);
        assert_eq!(gunzip_to_string(&path), "");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn assembler_bgzf_raw_concat_decodes_in_order() {
        let dir = unique_dir("asm_bgzf");
        // Produce bgzf shards exactly as VcfBodyShardWriter(Bgzf) does: body
        // through a VcfLocalWriter::Bgzf, finish() (appends EOF).
        let write_bgzf = |path: &Path, body: &str| {
            let mut w = VcfLocalWriter::with_compression(path, VcfCompressionType::Bgzf).unwrap();
            write_vcf_body_chunk(&mut w, body.as_bytes()).unwrap();
            w.finish().unwrap();
        };
        for (id, body) in [(0usize, "a\nb\n"), (1usize, "c\n")] {
            write_bgzf(&dir.join(format!("partition_{id:04}.vcf.body")), body);
        }
        // Header blocks: compress "##header\n#CHROM\n" and strip its EOF.
        let hpath = dir.join("hdr.bgz");
        write_bgzf(&hpath, "##header\n#CHROM\n");
        let header_blocks = bgzf_blocks_no_eof(&hpath).unwrap();
        std::fs::remove_file(&hpath).ok();

        let out = dir.join("out.vcf.gz");
        let tmp = dir.join("out.vcf.gz.part");
        let (tx, rx) = std::sync::mpsc::channel();
        let h = run_assembler_thread_bgzf(
            tmp.clone(),
            out.clone(),
            dir.clone(),
            header_blocks,
            rx,
            Arc::new(std::sync::atomic::AtomicBool::new(true)),
        );
        tx.send(ContigShardRange {
            first_shard_id: 0,
            end_shard_id: 1,
            output_lines: 2,
        })
        .unwrap();
        tx.send(ContigShardRange {
            first_shard_id: 1,
            end_shard_id: 2,
            output_lines: 1,
        })
        .unwrap();
        drop(tx);
        let total = h.join().unwrap().unwrap();
        assert_eq!(total, 3);
        assert_eq!(gunzip_to_string(&out), "##header\n#CHROM\na\nb\nc\n");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn assembler_discards_partial_output_when_not_finalized() {
        // On a mid-run failure the driver never sets `finalize`; the assembler must
        // NOT finish/rename its partial temp into the final output path — it must
        // discard the temp and produce no output file.
        use std::io::Write;
        let dir = unique_dir("asm_nofinal");
        let mut f = std::fs::File::create(dir.join("partition_0000.vcf.body")).unwrap();
        f.write_all(b"a\nb\n").unwrap();
        let out = dir.join("out.vcf");
        let tmp = dir.join("out.vcf.part");
        let writer = VcfLocalWriter::with_compression(&tmp, VcfCompressionType::Plain).unwrap();
        let (tx, rx) = std::sync::mpsc::channel();
        let h = run_assembler_thread(
            writer,
            out.clone(),
            tmp.clone(),
            dir.clone(),
            rx,
            Arc::new(std::sync::atomic::AtomicBool::new(false)), // driver "failed"
        );
        tx.send(ContigShardRange {
            first_shard_id: 0,
            end_shard_id: 1,
            output_lines: 2,
        })
        .unwrap();
        drop(tx); // channel closes, but finalize == false
        let total = h.join().unwrap().unwrap();
        assert_eq!(total, 0, "no rows finalized on failure");
        assert!(!out.exists(), "final output must NOT be created on failure");
        assert!(!tmp.exists(), "temp .part must be cleaned up on failure");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn assembler_bgzf_errors_on_shard_missing_eof_marker() {
        // A shard that does not end with the canonical 28-byte BGZF EOF marker must
        // produce a runtime error (not silent truncation) — the check must hold in
        // release builds too, so it cannot be a debug_assert.
        use std::io::Write;
        let dir = unique_dir("asm_bgzf_badeof");
        let mut f = std::fs::File::create(dir.join("partition_0000.vcf.body")).unwrap();
        f.write_all(b"this shard does not end with the bgzf eof marker")
            .unwrap();
        let out = dir.join("out.vcf.gz");
        let tmp = dir.join("out.vcf.gz.part");
        let (tx, rx) = std::sync::mpsc::channel();
        let h = run_assembler_thread_bgzf(
            tmp,
            out.clone(),
            dir.clone(),
            Vec::new(),
            rx,
            Arc::new(std::sync::atomic::AtomicBool::new(true)),
        );
        tx.send(ContigShardRange {
            first_shard_id: 0,
            end_shard_id: 1,
            output_lines: 1,
        })
        .unwrap();
        drop(tx);
        let res = h.join().unwrap();
        assert!(
            res.is_err(),
            "must error on a shard without the canonical EOF marker"
        );
        assert!(!out.exists(), "no output file on error");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn test_to_options_json_emits_pick_flags() {
        let config = AnnotateVcfConfig {
            everything: true,
            pick: true,
            pick_allele: true,
            per_gene: true,
            pick_allele_gene: true,
            flag_pick: true,
            flag_pick_allele: true,
            flag_pick_allele_gene: true,
            pick_order: Some("mane_select,tsl,canonical".to_string()),
            ..Default::default()
        };

        let json = config.to_options_json();
        assert!(json.contains("\"everything\":true"));
        assert!(json.contains("\"pick\":true"));
        assert!(json.contains("\"pick_allele\":true"));
        assert!(json.contains("\"per_gene\":true"));
        assert!(json.contains("\"pick_allele_gene\":true"));
        assert!(json.contains("\"flag_pick\":true"));
        assert!(json.contains("\"flag_pick_allele\":true"));
        assert!(json.contains("\"flag_pick_allele_gene\":true"));
        assert!(json.contains("\"pick_order\":\"mane_select,tsl,canonical\""));
    }

    #[test]
    fn test_to_options_json_emits_buffer_size() {
        let config = AnnotateVcfConfig {
            buffer_size: 1234,
            ..Default::default()
        };

        let json = config.to_options_json();
        assert!(json.contains("\"buffer_size\":1234"));
    }

    // Guards the I1 wiring bug: the workers=1 SQL path builds the AnnotateProvider
    // from options_json, so plugin_cache_root MUST round-trip through it (else the
    // plugin registry is never opened and CSQ plugin fields emit empty while the
    // header still lists them — a header/body width divergence).
    #[test]
    fn test_to_options_json_emits_plugin_cache_root() {
        let none = AnnotateVcfConfig::default().to_options_json();
        assert!(!none.contains("plugin_cache_root"));
        let config = AnnotateVcfConfig {
            plugin_cache_root: Some(std::path::PathBuf::from("/tmp/plugin_cache")),
            ..Default::default()
        };
        let json = config.to_options_json();
        assert!(json.contains("\"plugin_cache_root\":\"/tmp/plugin_cache\""));
    }

    #[test]
    fn test_to_options_json_preserves_plugin_order() {
        let config = AnnotateVcfConfig {
            plugins: Some(vec!["clinvar".into(), "cadd".into()]),
            ..Default::default()
        };
        let value: serde_json::Value = serde_json::from_str(&config.to_options_json()).unwrap();
        assert_eq!(value["plugins"], serde_json::json!(["clinvar", "cadd"]));

        let none: serde_json::Value =
            serde_json::from_str(&AnnotateVcfConfig::default().to_options_json()).unwrap();
        assert!(none.get("plugins").is_none());
    }

    #[test]
    fn test_to_options_json_preserves_selected_field_order() {
        let config = AnnotateVcfConfig {
            fields: Some(vec!["Allele".into(), "Gene".into(), "Consequence".into()]),
            ..Default::default()
        };
        let value: serde_json::Value = serde_json::from_str(&config.to_options_json()).unwrap();
        assert_eq!(
            value["fields"],
            serde_json::json!(["Allele", "Gene", "Consequence"])
        );
    }

    #[test]
    fn test_to_options_json_with_cache_format_emits_parquet() {
        let config = AnnotateVcfConfig::default();

        let json = config.to_options_json_with_cache_format();
        let value: serde_json::Value = serde_json::from_str(&json).unwrap();

        assert_eq!(value["cache_format"], "parquet");
    }

    #[test]
    fn concurrency_plan_serial_uses_single_lookup_partition() {
        let config = AnnotateVcfConfig::default();
        let plan = VepConcurrencyPlan::from_config(&config);
        assert_eq!(plan.lookup_partitions, 1);
        assert!(!plan.spawn_vcf_provider_open);
    }

    #[test]
    fn concurrency_plan_workers_drive_lookup_partitions() {
        let config = AnnotateVcfConfig {
            workers: 8,
            ..AnnotateVcfConfig::default()
        };
        let plan = VepConcurrencyPlan::from_config(&config);
        assert_eq!(plan.lookup_partitions, 8);
        assert!(plan.spawn_vcf_provider_open);
    }

    #[test]
    fn to_options_json_emits_workers_not_threads_or_forks() {
        let config = AnnotateVcfConfig {
            workers: 4,
            ..AnnotateVcfConfig::default()
        };
        let json: serde_json::Value = serde_json::from_str(&config.to_options_json()).unwrap();
        assert_eq!(json["workers"], 4);
        assert!(json.get("threads").is_none());
        assert!(json.get("forks").is_none());
        assert!(json.get("contig_parallelism").is_none());
        assert!(json.get("inline_lookup").is_none());
    }

    #[test]
    fn to_options_json_emits_the_colocated_switches_asked_for() {
        let config = AnnotateVcfConfig {
            colocated: ColocatedOptions {
                af: true,
                pubmed: true,
                ..ColocatedOptions::default()
            },
            ..AnnotateVcfConfig::default()
        };
        let json: serde_json::Value = serde_json::from_str(&config.to_options_json()).unwrap();
        assert_eq!(json["af"], true);
        assert_eq!(json["pubmed"], true);
        // Only the ones asked for: the rest stay absent rather than false.
        for key in [
            "check_existing",
            "af_1kg",
            "af_gnomade",
            "af_gnomadg",
            "max_af",
        ] {
            assert!(json.get(key).is_none(), "{key} should be absent");
        }
    }

    #[test]
    fn everything_leaves_the_colocated_switches_implied() {
        // `everything` turns them on anyway, and a header that has always read
        // `{"everything": true}` has to keep reading exactly that.
        let implied = AnnotateVcfConfig {
            everything: true,
            colocated: ColocatedOptions {
                af: true,
                check_existing: true,
                ..ColocatedOptions::default()
            },
            ..AnnotateVcfConfig::default()
        };
        let plain = AnnotateVcfConfig {
            everything: true,
            ..AnnotateVcfConfig::default()
        };
        assert_eq!(implied.to_options_json(), plain.to_options_json());
    }

    #[test]
    fn a_run_without_colocated_switches_serialises_as_it_always_did() {
        let config = AnnotateVcfConfig::default();
        let json: serde_json::Value = serde_json::from_str(&config.to_options_json()).unwrap();
        for (key, _) in ColocatedOptions::default().as_pairs() {
            assert!(json.get(key).is_none(), "{key} should be absent");
        }
    }

    #[test]
    fn test_to_options_json_does_not_emit_source_selectors() {
        let config = AnnotateVcfConfig {
            refseq: true,
            merged: true,
            ..Default::default()
        };

        let json = config.to_options_json();
        assert!(!json.contains("\"refseq\""));
        assert!(!json.contains("\"merged\""));
    }

    /// Ensembl VEP writes this header line from `OutputFactory/VCF.pm`:
    ///
    ///   '##INFO=<ID=%s,Number=.,Type=String,Description="Consequence
    ///    annotations from Ensembl VEP. Format: %s">'
    ///
    /// Byte parity with a VEP run requires the prefix to match exactly, so it is
    /// pinned here rather than described loosely.
    #[test]
    fn provenance_key_is_fixed_and_not_caller_controlled() {
        // A configurable key cannot be recognised again on re-annotation except
        // by inspecting content, and every content rule was either too loose or
        // too tight. The caller's name is an attribute instead.
        let lines = provenance_for(&named("vepyr"));
        let key = env!("CARGO_PKG_NAME");
        assert!(lines[0].starts_with(&format!("##{key}=")), "{}", lines[0]);
        assert!(
            lines[1].starts_with(&format!("##{key}-command-line=")),
            "{}",
            lines[1]
        );
        assert!(lines[0].contains("tool=\"vepyr"), "{}", lines[0]);
    }

    #[test]
    fn provenance_key_cannot_be_hijacked_by_any_configured_name() {
        // Names that previously produced a false or colliding key.
        for name in [
            "VEP",
            "contig",
            "INFO",
            "SAMPLE",
            "PEDIGREE",
            "",
            "has space",
        ] {
            let lines = provenance_for(&named(name));
            let key = env!("CARGO_PKG_NAME");
            for line in &lines {
                assert!(line.starts_with(&format!("##{key}")), "{name:?}: {line}");
            }
        }
    }

    #[test]
    fn stale_filter_keeps_every_line_that_is_not_an_exact_provenance_key() {
        for line in [
            "##audit=reviewed",
            r#"##audit="reviewed" engine="datafusion-bio-function-vep 1.0" status="approved""#,
            r#"##audit={"engine":"datafusion-bio-function-vep"}"#,
            "##SAMPLE=<ID=S1>",
            "##PEDIGREE=<ID=child>",
            "##VEPStatus=reviewed",
            "##contig=<ID=chr1,length=100>",
        ] {
            assert!(!is_stale_provenance_line(line), "{line}");
        }
    }

    #[test]
    fn stale_filter_removes_this_engines_own_provenance() {
        for line in provenance_for(&named("vepyr")) {
            assert!(is_stale_provenance_line(&line), "{line}");
        }
        // …including from a run that recorded a different product name.
        for line in provenance_for(&AnnotateVcfConfig::default()) {
            assert!(is_stale_provenance_line(&line), "{line}");
        }
    }

    #[test]
    fn stale_filter_removes_ensembl_vep_provenance() {
        assert!(is_stale_provenance_line("##VEP=\"v116.0\" API=\"v116\""));
        assert!(is_stale_provenance_line(
            "##VEP-command-line='vep --everything'"
        ));
    }

    #[test]
    fn stale_filter_keeps_unrelated_keys_that_merely_start_with_vep() {
        // Arbitrary meta-information keys are valid VCF. `##VEPStatus` is not
        // Ensembl provenance and the source header must keep it.
        for line in [
            "##VEPStatus=reviewed",
            "##VEPTools=custom",
            "##VEP_NOTES=see methods",
        ] {
            assert!(!is_stale_provenance_line(line), "{line}");
        }
    }

    #[test]
    fn stale_filter_removes_its_own_provenance_under_the_same_name() {
        let config = AnnotateVcfConfig {
            provenance_tool_name: Some("vepyr".to_string()),
            ..Default::default()
        };
        for line in provenance_for(&config) {
            assert!(is_stale_provenance_line(&line), "{line}");
        }
    }

    #[test]
    fn stale_filter_keeps_ordinary_header_lines() {
        for line in [
            "##fileformat=VCFv4.2",
            "##fileDate=20160824",
            "##contig=<ID=chr1,length=248956422,assembly=GRCh38>",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
            "##bcftools_normVersion=1.21+htslib-1.21",
        ] {
            assert!(!is_stale_provenance_line(line), "{line}");
        }
    }

    #[test]
    fn plugin_header_merge_replaces_stale_field_lines_exactly_once() {
        let existing = vec![
            "##fileformat=VCFv4.2".to_string(),
            "##CADD_RAW=stale description".to_string(),
            "##CADD_RAW=duplicate stale description".to_string(),
            "##NO_DESCRIPTION=stale description".to_string(),
            "##CADD_RAW_EXTRA=unrelated prefix match".to_string(),
            "##INFO=<ID=CADD_RAW,Number=1,Type=String,Description=\"ordinary INFO\">".to_string(),
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">".to_string(),
            "##ANGLE=<ID=calibration,Description=\"custom structured metadata\">".to_string(),
            "##ANGLE=\"<stale angle-leading description>\"".to_string(),
            "##VEP=stale provenance".to_string(),
        ];
        let fields = vec![
            "CADD_RAW".to_string(),
            "CADD_PHRED".to_string(),
            "NO_DESCRIPTION".to_string(),
            "ANGLE".to_string(),
        ];
        let descriptions = vec![
            (
                "CADD_PHRED".to_string(),
                "Current PHRED\nsecond line\r\ttail\u{7}".to_string(),
            ),
            ("CADD_RAW".to_string(), "Current raw score".to_string()),
            (
                "ANGLE".to_string(),
                "\u{7}<current angle-leading description>".to_string(),
            ),
        ];
        let provenance = vec!["##datafusion-bio-function-vep=current".to_string()];

        let merged =
            merge_annotation_header_lines(existing, &fields, &descriptions, provenance.clone());

        assert_eq!(
            merged,
            vec![
                "##fileformat=VCFv4.2",
                "##CADD_RAW_EXTRA=unrelated prefix match",
                "##INFO=<ID=CADD_RAW,Number=1,Type=String,Description=\"ordinary INFO\">",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "##ANGLE=<ID=calibration,Description=\"custom structured metadata\">",
                "##CADD_PHRED=Current PHRED\\nsecond line\\r\\ttail",
                "##CADD_RAW=Current raw score",
                "##ANGLE=\"<current angle-leading description>\"",
                provenance[0].as_str(),
            ]
        );
        assert_eq!(
            merge_annotation_header_lines(
                merged.clone(),
                &fields,
                &descriptions,
                provenance.clone(),
            ),
            merged,
            "re-annotation must neither lose structured metadata nor accumulate plugin headers"
        );
        assert!(
            merged
                .iter()
                .all(|line| !line.chars().any(|c| matches!(c, '\n' | '\r' | '\t')))
        );
        assert_eq!(
            merged
                .iter()
                .filter(|line| line.starts_with("##CADD_RAW="))
                .count(),
            1
        );
        assert!(
            !merged
                .iter()
                .any(|line| line.starts_with("##NO_DESCRIPTION=")),
            "a current field without a description must not retain a stale one"
        );
    }

    #[test]
    fn quoted_angle_leading_plugin_description_is_valid_vcf_metadata() {
        let rendered =
            sanitize_unstructured_header_value("\u{1}<threshold \"strict\" \\ calibrated>");
        assert_eq!(rendered, "\"<threshold \\\"strict\\\" \\\\ calibrated>\"");

        let input = format!(
            "##fileformat=VCFv4.2\n##ANGLE={rendered}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        );
        let mut reader = noodles_vcf::io::reader::Builder::default()
            .build_from_reader(std::io::Cursor::new(input.into_bytes()))
            .unwrap();
        reader.read_header().unwrap();
    }

    fn provenance_with_cache(config: &AnnotateVcfConfig, cache: &str) -> Vec<String> {
        provenance_header_lines(
            "/in/sample.vcf.gz",
            cache,
            Some("/out/sample.annotated.vcf"),
            config,
            CacheSourceType::Merged,
        )
    }

    fn named(name: &str) -> AnnotateVcfConfig {
        AnnotateVcfConfig {
            provenance_tool_name: Some(name.to_string()),
            ..Default::default()
        }
    }

    #[test]
    fn provenance_never_emits_an_embedded_newline() {
        // A newline is legal in a Unix path. Interpolated raw it would write an
        // extra physical header line — arbitrary metadata injection.
        let config = named("vepyr");
        for line in provenance_with_cache(&config, "/caches/evil\n##FILTER=<ID=INJECTED>") {
            assert!(!line.contains('\n'), "embedded newline: {line:?}");
            assert!(!line.contains('\r'), "embedded carriage return: {line:?}");
        }
    }

    #[test]
    fn provenance_escapes_quotes_in_attribute_values() {
        let config = named("vepyr");
        let identity = &provenance_with_cache(&config, "/caches/a\"b")[0];
        // The cache attribute must stay a single quoted value.
        assert!(identity.contains("cache=\"/caches/a\\\"b\""), "{identity}");
    }

    fn provenance_for(config: &AnnotateVcfConfig) -> Vec<String> {
        provenance_header_lines(
            "/in/sample.vcf.gz",
            "/caches/116_GRCh38_merged",
            Some("/out/sample.annotated.vcf"),
            config,
            CacheSourceType::Merged,
        )
    }

    #[test]
    fn provenance_records_tool_identity_and_cache() {
        let lines = provenance_for(&named("vepyr"));
        assert_eq!(lines.len(), 2);
        let key = env!("CARGO_PKG_NAME");
        assert!(lines[0].starts_with(&format!("##{key}=\"")), "{}", lines[0]);
        assert!(
            lines[0].contains("cache=\"/caches/116_GRCh38_merged\""),
            "{}",
            lines[0]
        );
        assert!(lines[0].contains("cache_type=\"merged\""), "{}", lines[0]);
        assert!(
            lines[0].contains("cache_format=\"parquet\""),
            "{}",
            lines[0]
        );
        assert!(
            lines[1].starts_with(&format!("##{key}-command-line='")),
            "{}",
            lines[1]
        );
    }

    #[test]
    fn provenance_tool_version_defaults_to_the_crate_version() {
        // Setting only the name must not record `tool="vepyr unknown"`.
        let identity = &provenance_for(&named("vepyr"))[0];
        assert!(
            identity.contains(&format!("tool=\"vepyr {}\"", env!("CARGO_PKG_VERSION"))),
            "{identity}"
        );
        assert!(!identity.contains("unknown"), "{identity}");
    }

    #[test]
    fn provenance_records_the_real_cache_format_not_the_backend_token() {
        // The header records the cache format and never sees a backend token,
        // so none can leak into an audit trail.
        let lines = provenance_header_lines(
            "/in.vcf",
            "/cache",
            Some("/out.vcf"),
            &AnnotateVcfConfig::default(),
            CacheSourceType::Merged,
        );
        assert!(
            lines[0].contains("cache_format=\"parquet\""),
            "{}",
            lines[0]
        );
        for line in &lines {
            assert!(!line.contains("backend"), "{line}");
        }
        // `to_options_json_with_cache_format` already puts cache_format into the
        // nested options object, so the invocation must not repeat it.
        assert_eq!(
            lines[1].matches("\"cache_format\"").count(),
            1,
            "cache_format duplicated in {}",
            lines[1]
        );
    }

    #[test]
    fn provenance_records_output_compression() {
        // `compression` selects the writer, so two runs differing only in it
        // produce different output and must not share provenance.
        let plain = AnnotateVcfConfig {
            compression: VcfCompressionType::Plain,
            ..Default::default()
        };
        let bgzf = AnnotateVcfConfig {
            compression: VcfCompressionType::Bgzf,
            ..Default::default()
        };
        assert_ne!(provenance_for(&plain)[1], provenance_for(&bgzf)[1]);
        assert!(
            provenance_for(&bgzf)[1].contains("bgzf"),
            "{}",
            provenance_for(&bgzf)[1]
        );
    }

    /// A caller that hands the annotated batches on has no output file. Its
    /// provenance must say so by omission, not by an invented value, and must
    /// otherwise be the sink's.
    #[test]
    fn provenance_without_an_output_omits_only_the_sink_facts() {
        let config = AnnotateVcfConfig::default();
        let with = provenance_header_lines(
            "/in.vcf",
            "/cache",
            Some("/out.vcf"),
            &config,
            CacheSourceType::Ensembl,
        );
        let without =
            provenance_header_lines("/in.vcf", "/cache", None, &config, CacheSourceType::Ensembl);
        assert_eq!(
            with[0], without[0],
            "the identity line does not depend on the output"
        );

        let parse = |line: &str| -> serde_json::Value {
            let json = line
                .split_once("-command-line='")
                .unwrap()
                .1
                .strip_suffix('\'')
                .unwrap();
            serde_json::from_str(json).unwrap()
        };
        let (mut with, without) = (parse(&with[1]), parse(&without[1]));
        assert!(without.get("output").is_none() && without.get("compression").is_none());
        let object = with.as_object_mut().unwrap();
        assert_eq!(object.remove("output").unwrap(), "/out.vcf");
        assert_eq!(object.remove("compression").unwrap(), "plain");
        assert_eq!(with, without, "everything else is identical");
    }

    /// Adding the sink facts after the fact must not change the line the sink
    /// has always written: key order is part of byte reproducibility.
    #[test]
    fn provenance_with_an_output_keeps_its_key_order() {
        let line = &provenance_header_lines(
            "/in.vcf",
            "/cache",
            Some("/out.vcf"),
            &AnnotateVcfConfig::default(),
            CacheSourceType::Ensembl,
        )[1];
        let position = |key: &str| line.find(&format!("\"{key}\":")).unwrap();
        let keys = [
            "engine",
            "compression",
            "input",
            "output",
            "cache",
            "reference_fasta",
            "plugin_cache_root",
            "options",
        ];
        assert!(
            keys.windows(2)
                .all(|pair| position(pair[0]) < position(pair[1])),
            "{line}"
        );
    }

    /// What outside callers get. The public entry point is the cache-type
    /// lookup followed by this body, which the sink calls as well.
    #[test]
    fn a_caller_with_no_output_gets_the_inputs_lines_then_provenance() {
        let existing = vec![
            "##fileformat=VCFv4.2".to_string(),
            "##fileDate=20160824".to_string(),
        ];
        let build = |output: Option<&str>| {
            annotation_header_lines_for(
                existing.clone(),
                "/in.vcf",
                "/caches/116_GRCh38_merged",
                output,
                &AnnotateVcfConfig::default(),
                CacheSourceType::Ensembl,
            )
            .unwrap()
        };
        let lines = build(None);
        assert_eq!(&lines[..2], &existing[..], "the input's lines come first");
        assert_eq!(lines.len(), 4);
        assert!(lines[2].starts_with(&format!("##{PROVENANCE_KEY}=")));
        assert!(lines[3].starts_with(&format!("##{PROVENANCE_KEY}-command-line='")));
        assert!(!lines[3].contains("\"output\"") && !lines[3].contains("\"compression\""));

        // The sink's call differs from it only in those two facts.
        let sunk = build(Some("/out.vcf"));
        assert_eq!(sunk[..3], lines[..3]);
        assert!(sunk[3].contains("\"output\":\"/out.vcf\""));
    }

    /// A caller writing its own VCF has to declare `CSQ` itself, and cannot
    /// derive the field list: it depends on `everything`, the cache source and
    /// the pick options, and on the plugin manifests. So the entry point hands
    /// over the description the sink would have written.
    #[test]
    fn a_caller_with_no_output_is_given_the_csq_description() {
        let partial = AnnotateVcfConfig {
            hgvs: true,
            ..AnnotateVcfConfig::default()
        };
        let (_lines, description) = annotation_header_lines_with_csq_for(
            vec!["##fileformat=VCFv4.2".to_string()],
            "/in.vcf",
            "/caches/116_GRCh38_merged",
            None,
            &partial,
            CacheSourceType::Ensembl,
        )
        .unwrap();

        // Exactly the string the sink puts in its own CSQ line.
        assert_eq!(
            description,
            csq_header_description(&partial, CacheSourceType::Ensembl).unwrap()
        );
        assert!(description.starts_with("Consequence annotations from Ensembl VEP. Format: "));

        // And it is the partial layout, not the `everything` one: the whole
        // point is that a caller cannot guess this.
        let everything = AnnotateVcfConfig {
            everything: true,
            ..AnnotateVcfConfig::default()
        };
        let full = csq_header_description(&everything, CacheSourceType::Ensembl).unwrap();
        assert_ne!(description, full);
        assert!(
            description.matches('|').count() < full.matches('|').count(),
            "a partial flag set declares fewer fields\n  partial: {description}\n  full: {full}"
        );
    }

    /// The cache type is read from the cache, so the cache has to exist: a
    /// caller gets an error naming it, never provenance for a guessed type.
    #[test]
    fn the_public_entry_point_refuses_a_cache_it_cannot_read() {
        let error = annotation_header_lines(
            vec!["##fileformat=VCFv4.2".to_string()],
            "/in.vcf",
            "/no/such/cache",
            None,
            &AnnotateVcfConfig::default(),
        )
        .unwrap_err();
        assert!(error.to_string().contains("/no/such/cache"), "{error}");
    }

    #[test]
    fn provenance_never_records_a_timestamp() {
        // A wall-clock stamp is what makes Ensembl VEP's own output differ
        // between two identical runs. Omitting it keeps output byte-reproducible.
        let config = AnnotateVcfConfig::default();
        for line in provenance_for(&config) {
            assert!(!line.contains("time="), "{line}");
            for year in ["202", "203"] {
                assert!(!line.contains(year), "looks like a date: {line}");
            }
        }
    }

    #[test]
    fn provenance_is_identical_across_runs() {
        let config = AnnotateVcfConfig::default();
        assert_eq!(provenance_for(&config), provenance_for(&config));
    }

    #[test]
    fn provenance_never_claims_to_be_ensembl_vep() {
        // Writing a `##VEP=` line would assert Ensembl VEP produced the file.
        let config = AnnotateVcfConfig {
            provenance_tool_name: Some("vepyr".to_string()),
            ..Default::default()
        };
        for line in provenance_for(&config) {
            assert!(!line.starts_with("##VEP"), "{line}");
        }
    }

    #[test]
    fn provenance_states_the_pinned_vep_target_when_the_cache_version_is_known() {
        let config = AnnotateVcfConfig {
            provenance_tool_name: Some("vepyr".to_string()),
            expected_cache_version: Some("116".to_string()),
            ..Default::default()
        };
        let identity = &provenance_for(&config)[0];
        assert!(identity.contains("cache_version=\"116\""), "{identity}");
        assert!(identity.contains("vep_codebase=\"116.0\""), "{identity}");
        assert!(identity.contains("api=\"116\""), "{identity}");
        assert!(identity.contains("ensembl=116.c0cf13d"), "{identity}");
        assert!(
            identity.contains("ensembl-variation=116.2fb834b"),
            "{identity}"
        );
    }

    #[test]
    fn provenance_omits_the_vep_target_when_the_cache_version_is_unknown() {
        // An unpinned run says nothing rather than guessing.
        let config = AnnotateVcfConfig::default();
        let identity = &provenance_for(&config)[0];
        assert!(!identity.contains("vep_codebase="), "{identity}");
        assert!(!identity.contains("cache_version="), "{identity}");
    }

    #[test]
    fn provenance_command_line_carries_paths_and_options() {
        let config = AnnotateVcfConfig {
            provenance_tool_name: Some("vepyr".to_string()),
            everything: true,
            hgvs: true,
            merged: true,
            reference_fasta_path: Some("/ref/GRCh38.fa".to_string()),
            ..Default::default()
        };
        let command_line = &provenance_for(&config)[1];
        for expected in [
            "/in/sample.vcf.gz",
            "/out/sample.annotated.vcf",
            "/caches/116_GRCh38_merged",
            "/ref/GRCh38.fa",
            "\"everything\":true",
            "\"hgvs\":true",
        ] {
            assert!(
                command_line.contains(expected),
                "missing {expected}: {command_line}"
            );
        }
    }

    #[test]
    fn test_csq_header_description_uses_the_ensembl_vep_prefix() {
        let config = AnnotateVcfConfig {
            everything: true,
            ..Default::default()
        };

        let description = csq_header_description(&config, CacheSourceType::Ensembl).unwrap();

        assert!(
            description.starts_with("Consequence annotations from Ensembl VEP. Format: "),
            "CSQ description must match Ensembl VEP byte for byte, got: {description}"
        );
    }

    /// The prefix is fixed regardless of cache source or PICK layout — only the
    /// field list after `Format: ` varies.
    #[test]
    fn test_csq_header_description_prefix_is_stable_across_cache_sources() {
        const PREFIX: &str = "Consequence annotations from Ensembl VEP. Format: ";
        for source in [
            CacheSourceType::Ensembl,
            CacheSourceType::RefSeq,
            CacheSourceType::Merged,
        ] {
            for flag_pick_allele_gene in [false, true] {
                let config = AnnotateVcfConfig {
                    everything: true,
                    flag_pick_allele_gene,
                    ..Default::default()
                };
                let description = csq_header_description(&config, source).unwrap();
                assert!(
                    description.starts_with(PREFIX),
                    "{source:?} (pick={flag_pick_allele_gene}) produced: {description}"
                );
            }
        }
    }

    #[test]
    fn test_csq_header_description_matches_vep_pick_layout() {
        let config = AnnotateVcfConfig {
            everything: true,
            flag_pick_allele_gene: true,
            ..Default::default()
        };

        let description = csq_header_description(&config, CacheSourceType::Ensembl).unwrap();
        assert!(description.starts_with("Consequence annotations from Ensembl VEP. Format: "));
        assert!(description.contains("|FLAGS|PICK|VARIANT_CLASS|"));
    }

    #[test]
    fn test_csq_header_description_omits_pick_for_filter_modes() {
        let config = AnnotateVcfConfig {
            everything: true,
            pick_allele_gene: true,
            ..Default::default()
        };

        let description = csq_header_description(&config, CacheSourceType::Ensembl).unwrap();
        assert!(!description.contains("|FLAGS|PICK|VARIANT_CLASS|"));
    }

    #[test]
    fn test_csq_header_description_uses_selected_field_order() {
        let config = AnnotateVcfConfig {
            fields: Some(vec![
                "Allele".into(),
                "Gene".into(),
                "Feature".into(),
                "Feature_type".into(),
                "Consequence".into(),
                "cDNA_position".into(),
                "CDS_position".into(),
                "Protein_position".into(),
                "Amino_acids".into(),
                "Codons".into(),
                "Existing_variation".into(),
            ]),
            ..Default::default()
        };

        let description = csq_header_description(&config, CacheSourceType::Ensembl).unwrap();

        assert_eq!(
            description,
            "Consequence annotations from Ensembl VEP. Format: Allele|Gene|Feature|Feature_type|Consequence|cDNA_position|CDS_position|Protein_position|Amino_acids|Codons|Existing_variation"
        );
    }

    #[cfg(feature = "parquet-cache")]
    #[test]
    fn test_csq_header_description_appends_plugin_fields_after_core_selection() {
        let root = unique_dir("core_fields_cadd_header");
        let plugin_dir = root.join("plugin/cadd");
        std::fs::create_dir_all(&plugin_dir).unwrap();
        std::fs::write(
            plugin_dir.join("manifest.json"),
            serde_json::json!({
                "plugin_name": "cadd",
                "source_manifest": "cadd.source.toml",
                "key_columns": ["start", "allele_string"],
                "match_columns": [],
                "value_columns": [
                    {"column": "phred", "csq_field": "CADD_PHRED", "type": "Utf8"},
                    {"column": "raw", "csq_field": "CADD_RAW", "type": "Utf8"}
                ],
                "chroms": [],
                "cache_source_version": null,
                "allele_match": "exact",
                "field_order": "declared"
            })
            .to_string(),
        )
        .unwrap();
        let config = AnnotateVcfConfig {
            fields: Some(vec![
                "Allele".into(),
                "Gene".into(),
                "Feature".into(),
                "Feature_type".into(),
                "Consequence".into(),
                "cDNA_position".into(),
                "CDS_position".into(),
                "Protein_position".into(),
                "Amino_acids".into(),
                "Codons".into(),
                "Existing_variation".into(),
            ]),
            plugin_cache_root: Some(root.clone()),
            plugins: Some(vec!["cadd".into()]),
            ..Default::default()
        };

        let description = csq_header_description(&config, CacheSourceType::Ensembl).unwrap();

        assert_eq!(
            description,
            "Consequence annotations from Ensembl VEP. Format: Allele|Gene|Feature|Feature_type|Consequence|cDNA_position|CDS_position|Protein_position|Amino_acids|Codons|Existing_variation|CADD_PHRED|CADD_RAW"
        );
        std::fs::remove_dir_all(root).ok();
    }

    #[test]
    fn test_vcf_sink_profile_summary_formats_stage_timings() {
        let mut profile = VcfSinkProfile::default();
        profile.stream_next += std::time::Duration::from_millis(10);
        profile.batch_to_lines += std::time::Duration::from_millis(20);
        profile.format_wait += std::time::Duration::from_millis(25);
        profile.write_records += std::time::Duration::from_millis(30);
        profile.writer_finish += std::time::Duration::from_millis(40);
        profile.batches = 2;
        profile.rows = 3;
        profile.lines = 4;
        profile.body_chunk_bytes = 5;
        profile.format_jobs = 6;
        profile.format_inflight_max = 7;
        profile.contig_partitions = 8;
        profile.contig_inflight_max = 9;

        let line = profile.summary_line();

        assert!(line.contains("[VEP_PROFILE] vcf_sink_profile"));
        assert!(line.contains("batches=2"));
        assert!(line.contains("rows=3"));
        assert!(line.contains("lines=4"));
        assert!(line.contains("body_chunk_bytes=5"));
        assert!(line.contains("format_jobs=6"));
        assert!(line.contains("format_inflight_max=7"));
        assert!(line.contains("contig_partitions=8"));
        assert!(line.contains("contig_inflight_max=9"));
        assert!(line.contains("stream_next=0.010s"));
        assert!(line.contains("batch_to_lines=0.020s"));
        assert!(line.contains("format_wait=0.025s"));
        assert!(line.contains("write_records=0.030s"));
        assert!(line.contains("writer_finish=0.040s"));
    }

    #[test]
    fn test_vcf_lines_to_body_chunk_appends_record_newlines() {
        let (chunk, lines) = vcf_lines_to_body_chunk(vec![
            VcfRecordLine {
                line: "chr1\t1\t.\tA\tC\t.\t.\t.".to_string(),
            },
            VcfRecordLine {
                line: "chr1\t2\t.\tG\tT\t.\t.\t.".to_string(),
            },
        ]);

        assert_eq!(lines, 2);
        assert_eq!(
            chunk,
            b"chr1\t1\t.\tA\tC\t.\t.\t.\nchr1\t2\t.\tG\tT\t.\t.\t.\n"
        );
    }

    /// The serial path SELECTs these columns and the sharded path projects the
    /// annotation plan by them. Two lists that must agree, so they are one list.
    #[test]
    fn the_select_list_names_exactly_the_projected_columns() {
        let names = annotation_output_columns(
            &["chrom", "start"],
            &["DP".to_string()],
            &["SAMPLE1_GT".to_string()],
            false,
        );
        assert_eq!(names, ["chrom", "start", "DP", "CSQ", "SAMPLE1_GT"]);
        assert_eq!(
            annotation_select_list(&names),
            "`chrom`, `start`, `DP`, \"CSQ\", `SAMPLE1_GT`"
        );
    }

    #[test]
    fn preserving_the_record_layout_carries_its_three_columns() {
        let names = annotation_output_columns(&["chrom"], &[], &[], true);
        assert_eq!(
            names,
            [
                "chrom",
                "CSQ",
                VCF_INFO_KEYS_COLUMN,
                VCF_FORMAT_KEYS_COLUMN,
                VCF_RAW_INFO_COLUMN
            ]
        );
        // Last, matching the reader's schema, and quoted like any other column.
        assert!(annotation_select_list(&names).ends_with(&format!(
            "`{VCF_INFO_KEYS_COLUMN}`, `{VCF_FORMAT_KEYS_COLUMN}`, `{VCF_RAW_INFO_COLUMN}`"
        )));
    }

    #[test]
    fn not_preserving_the_record_layout_carries_neither_column() {
        let names = annotation_output_columns(&["chrom"], &[], &[], false);
        assert_eq!(names, ["chrom", "CSQ"]);
    }
}
