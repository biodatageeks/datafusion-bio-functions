//! 1-based dense depth must keep the last block of a contig when reads cover
//! the contig's last base. The BAM is written by hand (BGZF with stored
//! deflate blocks), so the test needs no extra dependency.
use std::sync::Arc;

use datafusion::arrow::array::{Int16Array, Int32Array, StringArray};
use datafusion::physical_plan::ExecutionPlan;
use datafusion::prelude::*;
use futures::StreamExt;

use datafusion_bio_function_pileup::open_bam_provider_for_pileup;
use datafusion_bio_function_pileup::physical_exec::{PileupConfig, PileupExec};
use datafusion_bio_function_pileup::register_pileup_functions;

fn crc32(data: &[u8]) -> u32 {
    let mut crc: u32 = 0xFFFF_FFFF;
    for &b in data {
        crc ^= b as u32;
        for _ in 0..8 {
            let mask = (!(crc & 1)).wrapping_add(1);
            crc = (crc >> 1) ^ (0xEDB8_8320 & mask);
        }
    }
    !crc
}

fn bgzf_block(data: &[u8]) -> Vec<u8> {
    assert!(data.len() < 60000);
    let mut deflate = vec![0x01u8];
    let len = data.len() as u16;
    deflate.extend_from_slice(&len.to_le_bytes());
    deflate.extend_from_slice(&(!len).to_le_bytes());
    deflate.extend_from_slice(data);
    let total = 18 + deflate.len() + 8;
    let mut out = vec![
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0,
    ];
    out.extend_from_slice(&((total - 1) as u16).to_le_bytes());
    out.extend_from_slice(&deflate);
    out.extend_from_slice(&crc32(data).to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    out
}

fn reg2bin(beg: i32, end: i32) -> u16 {
    let end = end - 1;
    if beg >> 14 == end >> 14 {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as u16;
    }
    if beg >> 17 == end >> 17 {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as u16;
    }
    if beg >> 20 == end >> 20 {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as u16;
    }
    if beg >> 23 == end >> 23 {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as u16;
    }
    if beg >> 26 == end >> 26 {
        return (1 + (beg >> 26)) as u16;
    }
    0
}

fn write_bam(path: &str) {
    let contigs = [("chr1", 100i32), ("chrX", 50), ("chrY", 40)];
    let reads = [(0i32, 10i32, 20i32), (1, 29, 11), (1, 39, 11), (2, 0, 40)];
    let mut raw: Vec<u8> = Vec::new();
    raw.extend_from_slice(b"BAM\x01");
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for (n, l) in contigs.iter() {
        text.push_str(&format!("@SQ\tSN:{n}\tLN:{l}\n"));
    }
    raw.extend_from_slice(&(text.len() as i32).to_le_bytes());
    raw.extend_from_slice(text.as_bytes());
    raw.extend_from_slice(&(contigs.len() as i32).to_le_bytes());
    for (n, l) in contigs.iter() {
        raw.extend_from_slice(&((n.len() + 1) as i32).to_le_bytes());
        raw.extend_from_slice(n.as_bytes());
        raw.push(0);
        raw.extend_from_slice(&l.to_le_bytes());
    }
    for (i, (rid, start, n)) in reads.iter().enumerate() {
        let name = format!("r{i}");
        let mut rec: Vec<u8> = Vec::new();
        rec.extend_from_slice(&rid.to_le_bytes());
        rec.extend_from_slice(&start.to_le_bytes());
        rec.push((name.len() + 1) as u8);
        rec.push(60u8);
        rec.extend_from_slice(&reg2bin(*start, start + n).to_le_bytes());
        rec.extend_from_slice(&1u16.to_le_bytes()); // n_cigar_op
        rec.extend_from_slice(&0u16.to_le_bytes()); // flag
        rec.extend_from_slice(&n.to_le_bytes()); // l_seq
        rec.extend_from_slice(&(-1i32).to_le_bytes());
        rec.extend_from_slice(&(-1i32).to_le_bytes());
        rec.extend_from_slice(&0i32.to_le_bytes());
        rec.extend_from_slice(name.as_bytes());
        rec.push(0);
        rec.extend_from_slice(&((*n as u32) << 4).to_le_bytes()); // nM, op M = 0
        // 'A' = 1, two bases per byte
        rec.extend(std::iter::repeat_n(0x11u8, (*n as usize).div_ceil(2)));
        rec.extend(std::iter::repeat_n(40u8, *n as usize));
        raw.extend_from_slice(&(rec.len() as i32).to_le_bytes());
        raw.extend_from_slice(&rec);
    }
    let mut file = bgzf_block(&raw);
    file.extend_from_slice(&[
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0,
        0, 0, 0, 0,
    ]);
    std::fs::write(path, file).expect("write bam");
}

fn temp_bam(name: &str) -> String {
    let dir = std::env::temp_dir().join(format!("pileup_last_base_{}_{name}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("temp dir");
    let path = dir.join("ends.bam").to_string_lossy().to_string();
    write_bam(&path);
    path
}

async fn blocks(ctx: &SessionContext, sql: &str) -> Vec<(String, i32, i32, i16)> {
    let batches = ctx
        .sql(sql)
        .await
        .expect("sql")
        .collect()
        .await
        .expect("collect");
    let mut rows = Vec::new();
    for b in batches {
        let c = b.column(0).as_any().downcast_ref::<StringArray>().unwrap();
        let s = b.column(1).as_any().downcast_ref::<Int32Array>().unwrap();
        let e = b.column(2).as_any().downcast_ref::<Int32Array>().unwrap();
        let v = b.column(3).as_any().downcast_ref::<Int16Array>().unwrap();
        for i in 0..b.num_rows() {
            rows.push((c.value(i).to_string(), s.value(i), e.value(i), v.value(i)));
        }
    }
    rows.sort();
    rows
}

fn expected_one_based() -> Vec<(String, i32, i32, i16)> {
    [
        ("chr1", 11, 30, 1),
        ("chrX", 30, 39, 1),
        ("chrX", 40, 40, 2),
        ("chrX", 41, 50, 1),
        ("chrY", 1, 40, 1),
    ]
    .iter()
    .map(|(c, s, e, v)| (c.to_string(), *s, *e, *v))
    .collect()
}

#[tokio::test(flavor = "multi_thread")]
async fn one_based_blocks_keep_last_base_of_contig() {
    let path = temp_bam("blocks");
    let ctx = SessionContext::new();
    register_pileup_functions(&ctx);
    let rows = blocks(
        &ctx,
        &format!("SELECT contig, pos_start, pos_end, coverage FROM depth('{path}', false)"),
    )
    .await;
    assert_eq!(rows, expected_one_based());
    // The larger dense array must not add a position past the contig's end.
    assert_per_base_covers_each_contig_position_once(&ctx, &path).await;
}

#[tokio::test(flavor = "multi_thread")]
async fn one_based_blocks_keep_last_base_with_string_cigar() {
    let path = temp_bam("string_cigar");
    let ctx = SessionContext::new();
    let provider = open_bam_provider_for_pileup(path, false, false)
        .await
        .unwrap();
    ctx.register_table("reads", Arc::new(provider)).unwrap();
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
            binary_cigar: false,
            zero_based: false,
            ..PileupConfig::default()
        },
    );
    let mut rows = Vec::new();
    let mut stream = pileup.execute(0, ctx.task_ctx()).unwrap();
    while let Some(b) = stream.next().await {
        let b = b.unwrap();
        let c = b.column(0).as_any().downcast_ref::<StringArray>().unwrap();
        let s = b.column(1).as_any().downcast_ref::<Int32Array>().unwrap();
        let e = b.column(2).as_any().downcast_ref::<Int32Array>().unwrap();
        let v = b.column(3).as_any().downcast_ref::<Int16Array>().unwrap();
        for i in 0..b.num_rows() {
            rows.push((c.value(i).to_string(), s.value(i), e.value(i), v.value(i)));
        }
    }
    rows.sort();
    assert_eq!(rows, expected_one_based());
}

async fn assert_per_base_covers_each_contig_position_once(ctx: &SessionContext, path: &str) {
    for (zero_based, first) in [(false, 1), (true, 0)] {
        let sql = format!(
            "SELECT contig, COUNT(*), MIN(pos), MAX(pos), SUM(coverage) FROM depth('{path}', {zero_based}, true) GROUP BY contig ORDER BY contig"
        );
        let batches = ctx.sql(&sql).await.unwrap().collect().await.unwrap();
        let text = datafusion::arrow::util::pretty::pretty_format_batches(&batches)
            .unwrap()
            .to_string();
        // (contig, length, covered bases): chr1 20, chrX 11 + 11, chrY 40.
        for (contig, len, cov) in [("chr1", 100, 20), ("chrX", 50, 22), ("chrY", 40, 40)] {
            let row = format!(
                "| {contig} | {len} | {first} | {} | {cov} |",
                len - 1 + first
            );
            let found = text.lines().any(|l| {
                l.split_whitespace().collect::<String>()
                    == row.split_whitespace().collect::<String>()
            });
            assert!(
                found,
                "zero_based={zero_based}: missing row {row} in\n{text}"
            );
        }
    }
}
