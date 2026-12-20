//! Dense depth must keep the last block of a contig when a read runs past the
//! contig's end, as on a circular contig or with a header length that is too
//! short. The closing delta of such a read falls outside the dense array.
use datafusion::arrow::array::{Int16Array, Int32Array};
use datafusion_bio_function_pileup::cigar::apply_cigar_to_depth;
use datafusion_bio_function_pileup::coverage::dense_depth_to_record_batches;
use datafusion_bio_function_pileup::events::DenseContigDepth;
use datafusion_bio_function_pileup::schema::coverage_output_schema;

fn blocks(zero_based: bool) -> Vec<(i32, i32, i16)> {
    let offset = if zero_based { 0 } else { 1 };
    let mut depth = DenseContigDepth::new(50);
    // 0-based starts: 40 with 20M runs 10 bases past the end, 42 with 5M does not.
    for (start, cigar) in [(40u32, "20M"), (42, "5M")] {
        let (lo, hi) = apply_cigar_to_depth(start + offset, cigar, &mut depth.depth).unwrap();
        depth.update_bounds(lo, hi);
    }
    let schema = coverage_output_schema(zero_based);
    let batches = dense_depth_to_record_batches("chrM", &depth, &schema, 1024, zero_based).unwrap();
    let mut rows = Vec::new();
    for b in batches {
        let s = b.column(1).as_any().downcast_ref::<Int32Array>().unwrap();
        let e = b.column(2).as_any().downcast_ref::<Int32Array>().unwrap();
        let v = b.column(3).as_any().downcast_ref::<Int16Array>().unwrap();
        for i in 0..b.num_rows() {
            rows.push((s.value(i), e.value(i), v.value(i)));
        }
    }
    rows
}

#[test]
fn one_based_block_of_read_past_contig_end_ends_at_last_base() {
    assert_eq!(blocks(false), vec![(41, 42, 1), (43, 47, 2), (48, 50, 1)]);
}

#[test]
fn zero_based_block_of_read_past_contig_end_ends_at_contig_length() {
    assert_eq!(blocks(true), vec![(40, 42, 1), (42, 47, 2), (47, 50, 1)]);
}
