//! Block mode on the dense path must build the output of one contig at a time,
//! not queue the batches of every contig before the first one is emitted.
//!
//! A counting global allocator measures the live heap when the first batch
//! arrives and compares it with the size of the whole output. This file holds
//! a single test so that no other test allocates at the same time.

use std::alloc::{GlobalAlloc, Layout, System};
use std::collections::HashMap;
use std::sync::Arc;
use std::sync::atomic::{AtomicIsize, Ordering};

use datafusion::arrow::array::{Int16Array, Int32Array, RecordBatch, StringArray, UInt32Array};
use datafusion::arrow::datatypes::{DataType, Field, Schema};
use datafusion::datasource::MemTable;
use datafusion::physical_plan::ExecutionPlan;
use datafusion::prelude::*;
use datafusion_bio_function_pileup::PileupExec;
use datafusion_bio_function_pileup::physical_exec::PileupConfig;
use futures::StreamExt;

struct Counting;
static LIVE: AtomicIsize = AtomicIsize::new(0);

unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(l) };
        if !p.is_null() {
            LIVE.fetch_add(l.size() as isize, Ordering::SeqCst);
        }
        p
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(l) };
        if !p.is_null() {
            LIVE.fetch_add(l.size() as isize, Ordering::SeqCst);
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        unsafe { System.dealloc(p, l) };
        LIVE.fetch_sub(l.size() as isize, Ordering::SeqCst);
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        let q = unsafe { System.realloc(p, l, n) };
        if !q.is_null() {
            LIVE.fetch_add(n as isize - l.size() as isize, Ordering::SeqCst);
        }
        q
    }
}

#[global_allocator]
static GLOBAL: Counting = Counting;

fn live() -> isize {
    LIVE.load(Ordering::SeqCst)
}

const N_CONTIGS: usize = 20;
const LEN: usize = 50_000;

fn contig_name(i: usize) -> String {
    format!("c{i:02}")
}

/// One 1-base read at every position plus a second one at odd positions, so
/// depth alternates 1,2,1,2,... and every base is its own coverage block.
fn input_table() -> MemTable {
    let refs: Vec<String> = (0..N_CONTIGS)
        .map(|i| format!("{{\"name\":\"{}\",\"length\":{LEN}}}", contig_name(i)))
        .collect();
    let metadata = HashMap::from([(
        "bio.bam.reference_sequences".to_string(),
        format!("[{}]", refs.join(",")),
    )]);
    let schema = Arc::new(
        Schema::new(vec![
            Field::new("chrom", DataType::Utf8, true),
            Field::new("start", DataType::UInt32, true),
            Field::new("end", DataType::UInt32, true),
            Field::new("flags", DataType::UInt32, false),
            Field::new("cigar", DataType::Utf8, false),
            Field::new("mapping_quality", DataType::UInt32, false),
        ])
        .with_metadata(metadata),
    );

    let mut batches = Vec::new();
    for i in 0..N_CONTIGS {
        let name = contig_name(i);
        let mut starts: Vec<Option<u32>> = Vec::new();
        for p in 0..LEN {
            starts.push(Some(p as u32));
            if p % 2 == 1 {
                starts.push(Some(p as u32));
            }
        }
        let n = starts.len();
        let ends: Vec<Option<u32>> = starts.iter().map(|s| s.map(|v| v + 1)).collect();
        let chroms: Vec<Option<&str>> = (0..n).map(|_| Some(name.as_str())).collect();
        batches.push(
            RecordBatch::try_new(
                schema.clone(),
                vec![
                    Arc::new(StringArray::from(chroms)),
                    Arc::new(UInt32Array::from(starts)),
                    Arc::new(UInt32Array::from(ends)),
                    Arc::new(UInt32Array::from(vec![0u32; n])),
                    Arc::new(StringArray::from(vec!["1M"; n])),
                    Arc::new(UInt32Array::from(vec![60u32; n])),
                ],
            )
            .unwrap(),
        );
    }
    MemTable::try_new(schema, vec![batches]).unwrap()
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn block_mode_emits_first_contig_before_building_the_rest() {
    let ctx = SessionContext::new();
    ctx.register_table("reads", Arc::new(input_table()))
        .unwrap();
    let plan = ctx
        .table("reads")
        .await
        .unwrap()
        .create_physical_plan()
        .await
        .unwrap();

    let pileup = PileupExec::new(
        plan,
        PileupConfig {
            zero_based: true,
            per_base: false,
            ..PileupConfig::default()
        },
    );
    let base = live();
    let mut stream = pileup.execute(0, ctx.task_ctx()).unwrap();
    let mut out: Vec<RecordBatch> = vec![stream.next().await.unwrap().unwrap()];
    let at_first = live() - base;
    while let Some(r) = stream.next().await {
        out.push(r.unwrap());
    }
    drop(stream);
    drop(pileup);
    let output_total = live() - base;

    // The values are right: contig by contig in order, one block per base.
    let mut expected_contig = 0usize;
    let mut expected_pos = 0i32;
    for b in &out {
        let contig = b.column(0).as_any().downcast_ref::<StringArray>().unwrap();
        let start = b.column(1).as_any().downcast_ref::<Int32Array>().unwrap();
        let end = b.column(2).as_any().downcast_ref::<Int32Array>().unwrap();
        let cov = b.column(3).as_any().downcast_ref::<Int16Array>().unwrap();
        for r in 0..b.num_rows() {
            if expected_pos as usize == LEN {
                expected_contig += 1;
                expected_pos = 0;
            }
            assert_eq!(contig.value(r), contig_name(expected_contig));
            assert_eq!(start.value(r), expected_pos);
            assert_eq!(end.value(r), expected_pos + 1);
            assert_eq!(cov.value(r), if expected_pos % 2 == 1 { 2 } else { 1 });
            expected_pos += 1;
        }
    }
    assert_eq!(expected_contig, N_CONTIGS - 1);
    assert_eq!(expected_pos as usize, LEN);

    // The dense arrays of all contigs (4 bytes per base) are still live at the
    // first batch; the output of all contigs but the first must not be.
    let dense_total = (N_CONTIGS * (LEN + 1) * 4) as isize;
    assert!(
        output_total > 2 * dense_total,
        "output ({output_total} bytes) is too small next to the dense arrays ({dense_total} bytes)"
    );
    let limit = dense_total + 3 * output_total / N_CONTIGS as isize;
    assert!(
        at_first < limit,
        "{at_first} bytes live at the first batch, more than the dense arrays plus a few \
         contigs' output ({limit} bytes); the whole output is {output_total} bytes"
    );
}
