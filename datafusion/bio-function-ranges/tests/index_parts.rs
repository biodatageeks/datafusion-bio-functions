//! A `NearestIntervalIndex` taken apart (`parts`) and put back together (`from_parts`), its
//! arrays owned or shared (`IndexArray`), answers like the index built in place.

use std::sync::Arc;

use coitrees::{COITree, Interval, IntervalTree};
use datafusion_bio_function_ranges::IndexArray;
use datafusion_bio_function_ranges::nearest_index::{
    IntervalRecord, NearestIntervalIndex, Position,
};

/// A fixed linear congruential sequence of values below `bound`.
fn sequence(seed: u64) -> impl FnMut(u64) -> u64 {
    let mut state = seed;
    move |bound| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) % bound
    }
}

fn records(n: usize, seed: u64) -> Vec<IntervalRecord> {
    let mut next = sequence(seed);
    (0..n)
        .map(|position| {
            let start = next(50_000) as i32;
            IntervalRecord {
                start,
                end: start + 1 + next(400) as i32,
                position,
            }
        })
        .collect()
}

fn queries(n: usize, seed: u64) -> Vec<(i32, i32)> {
    let mut next = sequence(seed);
    (0..n)
        .map(|_| {
            let start = next(51_000) as i32 - 500;
            (start, start + next(600) as i32)
        })
        .collect()
}

fn shared<T: Send + Sync + 'static>(values: Vec<T>) -> IndexArray<T> {
    IndexArray::shared(Arc::new(values))
}

/// `index` rebuilt from its parts, every array shared.
fn rebuilt(index: &NearestIntervalIndex) -> NearestIntervalIndex {
    let (_, by_start, prefix_max_end, by_end) = index.parts();
    NearestIntervalIndex::from_parts(
        COITree::new(by_start.iter()),
        shared(by_start.to_vec()),
        shared(prefix_max_end.to_vec()),
        shared(by_end.to_vec()),
    )
    .unwrap()
}

fn assert_same_answers(built: &NearestIntervalIndex, other: &NearestIntervalIndex) {
    for (start, end) in queries(300, 11) {
        for include_overlaps in [true, false] {
            for half_open in [true, false] {
                assert_eq!(
                    built.nearest_one(start, end, include_overlaps, half_open),
                    other.nearest_one(start, end, include_overlaps, half_open),
                    "nearest_one({start}, {end}, {include_overlaps}, {half_open})"
                );
                let (mut a, mut b) = (Vec::new(), Vec::new());
                built.nearest_k(start, end, 3, include_overlaps, half_open, &mut a);
                other.nearest_k(start, end, 3, include_overlaps, half_open, &mut b);
                assert_eq!(
                    a, b,
                    "nearest_k({start}, {end}, 3, {include_overlaps}, {half_open})"
                );
            }
        }
    }
}

#[test]
fn nearest_index_from_shared_parts_answers_like_built() {
    let built = NearestIntervalIndex::from_records(records(2_000, 7));
    assert_same_answers(&built, &rebuilt(&built));
}

#[test]
fn nearest_parts_compute_by_end_when_never_needed() {
    let index = NearestIntervalIndex::from_records(records(500, 3));
    let (tree, by_start, _, by_end) = index.parts();
    assert_eq!(tree.len(), by_start.len());
    assert_eq!(by_end.len(), by_start.len());
    let key = |iv: &Interval<Position>| (iv.last, iv.first, iv.metadata);
    assert!(by_end.windows(2).all(|w| key(&w[0]) <= key(&w[1])));
}

#[test]
fn nearest_from_parts_rejects_inconsistent_parts() {
    let index = NearestIntervalIndex::from_records(records(100, 5));
    let (_, by_start, prefix_max_end, by_end) = index.parts();
    let n = by_start.len();
    let tree = || COITree::new(by_start.iter());
    let short_by_end = NearestIntervalIndex::from_parts(
        tree(),
        shared(by_start.to_vec()),
        shared(prefix_max_end.to_vec()),
        shared(by_end[..n - 1].to_vec()),
    );
    assert!(short_by_end.is_err());
    let mut long_prefix = prefix_max_end.to_vec();
    long_prefix.push(i32::MAX);
    let long_prefix = NearestIntervalIndex::from_parts(
        tree(),
        shared(by_start.to_vec()),
        shared(long_prefix),
        shared(by_end.to_vec()),
    );
    assert!(long_prefix.is_err());
    let other_tree = NearestIntervalIndex::from_parts(
        COITree::new(by_start[..n - 1].iter()),
        shared(by_start.to_vec()),
        shared(prefix_max_end.to_vec()),
        shared(by_end.to_vec()),
    );
    assert!(other_tree.is_err());
}

#[test]
fn empty_nearest_index_round_trips() {
    let empty = rebuilt(&NearestIntervalIndex::from_records(Vec::new()));
    assert!(empty.is_empty());
    assert_eq!(empty.nearest_one(0, 10, true, true), None);
}

#[test]
fn shared_parts_outlive_the_callers_arc() {
    let built = NearestIntervalIndex::from_records(records(1_000, 9));
    let (_, by_start, prefix_max_end, by_end) = built.parts();
    let arrays = (
        Arc::new(by_start.to_vec()),
        Arc::new(prefix_max_end.to_vec()),
        Arc::new(by_end.to_vec()),
    );
    let index = NearestIntervalIndex::from_parts(
        COITree::new(by_start.iter()),
        IndexArray::shared(
            Arc::clone(&arrays.0) as Arc<dyn AsRef<[Interval<Position>]> + Send + Sync>
        ),
        IndexArray::shared(Arc::clone(&arrays.1) as Arc<dyn AsRef<[i32]> + Send + Sync>),
        IndexArray::shared(
            Arc::clone(&arrays.2) as Arc<dyn AsRef<[Interval<Position>]> + Send + Sync>
        ),
    )
    .unwrap();
    drop(arrays);
    assert_same_answers(&built, &index);
}

#[test]
fn index_array_clone_shares_or_copies() {
    let shared_array = shared(vec![1, 2, 3]);
    assert_eq!(shared_array.clone().as_ptr(), shared_array.as_ptr());
    let owned = IndexArray::owned(vec![1, 2, 3]);
    let copy = owned.clone();
    assert_ne!(copy.as_ptr(), owned.as_ptr());
    assert_eq!(&*copy, &*owned);
    assert_eq!(&*copy, &*shared_array);
}
