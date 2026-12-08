pub mod array_utils;
pub mod cluster;
pub mod complement;
pub mod count_overlaps;
pub mod filter_op;
pub mod grouped_stream;
pub mod interval_tree;
pub mod merge;
pub mod nearest;
pub mod nearest_index;
pub mod overlap;
pub mod physical_planner;
pub mod session_context;
pub mod subtract;
pub mod table_function;

// Re-export key types
pub use cluster::ClusterProvider;
pub use complement::ComplementProvider;
pub use count_overlaps::{CountOverlapsExec, CountOverlapsIndex, CountOverlapsProvider};
pub use filter_op::FilterOp;
pub use interval_tree::{build_coitree_from_batches, build_count_index_from_batches};
pub use merge::{MergeExec, MergeProvider};
pub use nearest::{NearestExec, NearestProvider, build_nearest_indexes};
pub use overlap::{OverlapOutputMode, OverlapProvider};
pub use physical_planner::BioQueryPlanner;
pub use physical_planner::IntervalJoinPhysicalOptimizationRule;
pub use physical_planner::intervals::{ColInterval, ColIntervals, parse as parse_intervals};
pub use physical_planner::joins::interval_join::{
    IntervalJoinExec, PrebuiltBuildSide, build_prebuilt_build_side,
};
pub use session_context::{Algorithm, BioConfig, BioSessionExt, create_bio_session};
pub use subtract::{SubtractExec, SubtractProvider};
pub use table_function::register_ranges_functions;
