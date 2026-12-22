//! `IntervalJoinExec` with a build side built before the join (`PrebuiltBuildSide`).

use std::sync::Arc;

use coitrees::{COITree, IntervalTree};
use datafusion::arrow::array::{Int32Array, RecordBatch, StringArray};
use datafusion::arrow::datatypes::{DataType, Field, Schema, SchemaRef};
use datafusion::arrow::util::display::array_value_to_string;
use datafusion::catalog::TableProvider;
use datafusion::common::tree_node::{TreeNode, TreeNodeRecursion};
use datafusion::datasource::MemTable;
use datafusion::datasource::memory::MemorySourceConfig;
use datafusion::datasource::source::DataSourceExec;
use datafusion::execution::TaskContext;
use datafusion::logical_expr::Operator;
use datafusion::physical_expr::expressions::{binary, col};
use datafusion::physical_plan::empty::EmptyExec;
use datafusion::physical_plan::filter::FilterExec;
use datafusion::physical_plan::joins::PartitionMode;
use datafusion::physical_plan::{
    ChildrenPropertiesMode, ExecutionPlan, ExecutionPlanProperties, ReplaceChildrenOptions,
    execute_stream,
};
use datafusion::prelude::{SessionConfig, SessionContext};
use datafusion_bio_function_ranges::session_context::{Algorithm, BioSessionExt};
use datafusion_bio_function_ranges::{
    FilterOp, IntervalJoinExec, OverlapProvider, PrebuiltBuildSide, build_prebuilt_build_side,
};
use futures::TryStreamExt;

fn interval_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("contig", DataType::Utf8, false),
        Field::new("pos_start", DataType::Int32, false),
        Field::new("pos_end", DataType::Int32, false),
    ]))
}

/// `n` pseudo-random intervals on a few contigs (a fixed linear congruential sequence).
fn interval_batch(n: usize, seed: u64) -> RecordBatch {
    let mut state = seed;
    let mut next = |bound: u64| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) % bound
    };
    let contigs = ["chr1", "chr2", "chr10", "chrX"];
    let (mut c, mut s, mut e) = (Vec::new(), Vec::new(), Vec::new());
    for _ in 0..n {
        c.push(contigs[next(4) as usize]);
        let start = next(50_000) as i32;
        s.push(start);
        e.push(start + 1 + next(400) as i32);
    }
    RecordBatch::try_new(
        interval_schema(),
        vec![
            Arc::new(StringArray::from(c)),
            Arc::new(Int32Array::from(s)),
            Arc::new(Int32Array::from(e)),
        ],
    )
    .unwrap()
}

fn memory_plan(batch: RecordBatch, parts: usize) -> Arc<dyn ExecutionPlan> {
    let size = batch.num_rows().div_ceil(parts);
    let partitions = (0..parts)
        .map(|p| {
            let offset = (p * size).min(batch.num_rows());
            vec![batch.slice(offset, size.min(batch.num_rows() - offset))]
        })
        .collect::<Vec<_>>();
    DataSourceExec::from_data_source(
        MemorySourceConfig::try_new(&partitions, batch.schema(), None).unwrap(),
    )
}

/// The rows of `batches` as sorted strings (a multiset).
fn row_multiset(batches: &[RecordBatch]) -> Vec<String> {
    let mut rows = Vec::new();
    for batch in batches {
        for row in 0..batch.num_rows() {
            let cells: Vec<String> = batch
                .columns()
                .iter()
                .map(|c| array_value_to_string(c, row).unwrap())
                .collect();
            rows.push(cells.join("|"));
        }
    }
    rows.sort();
    rows
}

async fn run_partitions(plan: Arc<dyn ExecutionPlan>, ctx: Arc<TaskContext>) -> Vec<RecordBatch> {
    let mut out = Vec::new();
    for p in 0..plan.output_partitioning().partition_count() {
        let stream = plan.execute(p, Arc::clone(&ctx)).unwrap();
        out.extend(stream.try_collect::<Vec<_>>().await.unwrap());
    }
    out
}

/// The interval join of an overlap query in mode `CollectLeft`, its probe side in 3 partitions.
async fn planned_join(ctx: &SessionContext) -> Arc<IntervalJoinExec> {
    ctx.register_table(
        "a",
        Arc::new(
            MemTable::try_new(interval_schema(), vec![vec![interval_batch(2_000, 1)]]).unwrap(),
        ),
    )
    .unwrap();
    ctx.register_table(
        "b",
        Arc::new(
            MemTable::try_new(interval_schema(), vec![vec![interval_batch(3_000, 2)]]).unwrap(),
        ),
    )
    .unwrap();
    let cols = vec![
        "contig".to_string(),
        "pos_start".to_string(),
        "pos_end".to_string(),
    ];
    let provider = OverlapProvider::new(
        Arc::new(ctx.clone()),
        "a".into(),
        "b".into(),
        interval_schema().as_ref().clone(),
        interval_schema().as_ref().clone(),
        cols.clone(),
        cols,
        FilterOp::Strict,
    );
    let plan = provider.scan(&ctx.state(), None, &[], None).await.unwrap();
    let mut join = None;
    plan.apply(|node| {
        if let Some(j) = node.downcast_ref::<IntervalJoinExec>() {
            join = Some((
                Arc::clone(&j.left),
                Arc::clone(&j.right),
                j.on.clone(),
                j.filter.clone(),
                j.intervals.clone(),
                j.join_type,
                j.projection.clone(),
                j.null_equals_null,
            ));
            return Ok(TreeNodeRecursion::Stop);
        }
        Ok(TreeNodeRecursion::Continue)
    })
    .unwrap();
    let (left, right, on, filter, intervals, join_type, projection, null_equals_null) =
        join.expect("no IntervalJoinExec in the overlap plan");
    let rows = datafusion::physical_plan::collect(right, ctx.task_ctx())
        .await
        .unwrap();
    let rows = datafusion::arrow::compute::concat_batches(&rows[0].schema(), &rows).unwrap();
    Arc::new(
        IntervalJoinExec::try_new(
            left,
            memory_plan(rows, 3),
            on,
            filter,
            intervals,
            &join_type,
            projection,
            PartitionMode::CollectLeft,
            null_equals_null,
            Algorithm::Coitrees,
            false,
        )
        .unwrap(),
    )
}

async fn build_side(join: &IntervalJoinExec, ctx: &SessionContext) -> PrebuiltBuildSide {
    let on_left = join.on.iter().map(|(l, _)| Arc::clone(l)).collect();
    let input = execute_stream(Arc::clone(&join.left), ctx.task_ctx()).unwrap();
    build_prebuilt_build_side(
        input,
        on_left,
        join.intervals.left_interval.clone(),
        Algorithm::Coitrees,
    )
    .await
    .unwrap()
}

fn with_build_side(
    join: &IntervalJoinExec,
    algorithm: Algorithm,
    build: Arc<PrebuiltBuildSide>,
) -> datafusion::common::Result<IntervalJoinExec> {
    IntervalJoinExec::try_new_with_build_side(
        Arc::new(EmptyExec::new(join.left.schema())),
        Arc::clone(&join.right),
        join.on.clone(),
        join.filter.clone(),
        join.intervals.clone(),
        &join.join_type,
        join.projection.clone(),
        join.null_equals_null,
        algorithm,
        false,
        build,
    )
}

fn session() -> SessionContext {
    SessionContext::new_with_bio(SessionConfig::new().with_target_partitions(4))
}

#[tokio::test]
async fn prebuilt_build_side_gives_the_rows_of_collect_left() {
    let ctx = session();
    let join = planned_join(&ctx).await;
    let expected = row_multiset(&run_partitions(join.clone(), ctx.task_ctx()).await);
    assert!(!expected.is_empty());

    // Built once from the left input; and taken apart and put back together.
    let built = build_side(&join, &ctx).await;
    let left_rows: usize =
        datafusion::physical_plan::collect(Arc::clone(&join.left), ctx.task_ctx())
            .await
            .unwrap()
            .iter()
            .map(RecordBatch::num_rows)
            .sum();
    assert_eq!(built.num_rows(), left_rows);
    let (entries, batch) = built.parts().unwrap();
    let keys = entries.iter().map(|(k, _)| *k).collect();
    let trees: Vec<COITree<usize, u32>> = entries.iter().map(|(_, t)| (*t).clone()).collect();
    assert!(trees.iter().all(|t| !t.is_empty()));
    let rebuilt = PrebuiltBuildSide::from_parts(keys, trees, batch.clone()).unwrap();

    for side in [Arc::new(built), Arc::new(rebuilt)] {
        let prebuilt = with_build_side(&join, Algorithm::Coitrees, side).unwrap();
        let got = row_multiset(&run_partitions(Arc::new(prebuilt), ctx.task_ctx()).await);
        assert_eq!(got, expected);
    }
}

#[tokio::test]
async fn prebuilt_build_side_must_match_the_join() {
    let ctx = session();
    let join = planned_join(&ctx).await;
    let built = Arc::new(build_side(&join, &ctx).await);

    // The probe follows the build side's algorithm.
    for algorithm in [
        Algorithm::CoitreesCountOverlaps,
        Algorithm::CoitreesNearest,
        Algorithm::Lapper,
    ] {
        let err = with_build_side(&join, algorithm, Arc::clone(&built))
            .unwrap_err()
            .to_string();
        assert!(err.contains("algorithm"), "{algorithm:?}: {err}");
    }

    // A left child with another schema than the build side's rows is rejected, also on a copy
    // of the join with new children.
    let ok: Arc<dyn ExecutionPlan> =
        Arc::new(with_build_side(&join, Algorithm::Coitrees, Arc::clone(&built)).unwrap());
    let narrow = Arc::new(Schema::new(vec![Field::new(
        "contig",
        DataType::Utf8,
        false,
    )]));
    let replaced = ok.replace_children(
        vec![Arc::new(EmptyExec::new(narrow)), Arc::clone(&join.right)],
        ReplaceChildrenOptions::new(ChildrenPropertiesMode::Recompute),
    );
    assert!(replaced.is_err());
}

/// What a plan declares about its output: its equivalences and its partitioning.
fn declared(plan: &dyn ExecutionPlan) -> String {
    let props = plan.properties();
    format!(
        "{} / {}",
        props.equivalence_properties(),
        props.output_partitioning()
    )
}

#[tokio::test]
async fn prebuilt_build_side_ignores_the_properties_of_the_left_child() {
    let ctx = session();
    let join = planned_join(&ctx).await;
    let built = Arc::new(build_side(&join, &ctx).await);

    // A left child that declares pos_start = pos_end, which no build-side row satisfies.
    let schema = join.left.schema();
    let equal = binary(
        col("pos_start", &schema).unwrap(),
        Operator::Eq,
        col("pos_end", &schema).unwrap(),
        &schema,
    )
    .unwrap();
    let claiming: Arc<dyn ExecutionPlan> = Arc::new(
        FilterExec::try_new(equal, Arc::new(EmptyExec::new(Arc::clone(&schema)))).unwrap(),
    );
    let schema_only =
        || -> Arc<dyn ExecutionPlan> { Arc::new(EmptyExec::new(Arc::clone(&schema))) };
    let over = |left: Arc<dyn ExecutionPlan>| {
        IntervalJoinExec::try_new_with_build_side(
            left,
            Arc::clone(&join.right),
            join.on.clone(),
            join.filter.clone(),
            join.intervals.clone(),
            &join.join_type,
            join.projection.clone(),
            join.null_equals_null,
            Algorithm::Coitrees,
            false,
            Arc::clone(&built),
        )
        .unwrap()
    };
    let reference = over(schema_only());

    // A join that collects that child declares the equality...
    let collecting = IntervalJoinExec::try_new(
        Arc::clone(&claiming),
        Arc::clone(&join.right),
        join.on.clone(),
        join.filter.clone(),
        join.intervals.clone(),
        &join.join_type,
        join.projection.clone(),
        PartitionMode::CollectLeft,
        join.null_equals_null,
        Algorithm::Coitrees,
        false,
    )
    .unwrap();
    assert_ne!(declared(&collecting), declared(&reference));

    // ...a join over the prebuilt build side does not, nor do its copies with new children or
    // with a projection.
    let prebuilt = over(Arc::clone(&claiming));
    assert_eq!(declared(&prebuilt), declared(&reference));
    let copy = (Arc::new(over(schema_only())) as Arc<dyn ExecutionPlan>)
        .replace_children(
            vec![Arc::clone(&claiming), Arc::clone(&join.right)],
            ReplaceChildrenOptions::new(ChildrenPropertiesMode::Recompute),
        )
        .unwrap();
    assert_eq!(declared(copy.as_ref()), declared(&reference));
    let all: Vec<usize> = (0..prebuilt.schema().fields().len()).collect();
    assert_eq!(
        declared(&prebuilt.with_projection(Some(all.clone())).unwrap()),
        declared(&reference.with_projection(Some(all)).unwrap()),
    );
}

#[test]
fn from_parts_rejects_inconsistent_parts() {
    let tree: COITree<usize, u32> = COITree::new([coitrees::Interval::new(1, 5, 0usize)].iter());
    let batch = interval_batch(1, 1);
    let trees = || vec![tree.clone(), tree.clone()];
    assert!(PrebuiltBuildSide::from_parts(vec![1], trees(), batch.clone()).is_err());
    assert!(PrebuiltBuildSide::from_parts(vec![7, 7], trees(), batch.clone()).is_err());
    assert!(PrebuiltBuildSide::from_parts(vec![7, 8], trees(), batch).is_ok());
}
