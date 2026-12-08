//! The arrays of the interval indexes, owned by the index or shared with other owners.

use std::fmt;
use std::ops::Deref;
use std::sync::Arc;

/// An array of an interval index (`NearestIntervalIndex`, `CountOverlapIndex`): owned by the
/// index (built in place, as by `NearestIntervalIndex::from_records`), or shared with other
/// owners through an `Arc` - for example an index file that a distributed engine maps into
/// memory once per process and lends to every task, instead of every task building its own
/// copy. The index reads the array as a slice either way. This type never reads or
/// reinterprets bytes: whoever shares an array provides it as a slice of `T`.
pub struct IndexArray<T>(Storage<T>);

enum Storage<T> {
    Owned(Vec<T>),
    Shared(Arc<dyn AsRef<[T]> + Send + Sync>),
}

impl<T> IndexArray<T> {
    /// An array owned by the index.
    pub fn owned(values: Vec<T>) -> Self {
        Self(Storage::Owned(values))
    }

    /// An array shared with other owners; the index keeps it alive while it holds it.
    pub fn shared(values: Arc<dyn AsRef<[T]> + Send + Sync>) -> Self {
        Self(Storage::Shared(values))
    }
}

impl<T> From<Vec<T>> for IndexArray<T> {
    fn from(values: Vec<T>) -> Self {
        Self::owned(values)
    }
}

impl<T> Deref for IndexArray<T> {
    type Target = [T];

    fn deref(&self) -> &[T] {
        match &self.0 {
            Storage::Owned(values) => values,
            Storage::Shared(values) => AsRef::<[T]>::as_ref(&**values),
        }
    }
}

/// A shared array is cloned by its `Arc`, without copying the values; an owned one is copied.
impl<T: Clone> Clone for IndexArray<T> {
    fn clone(&self) -> Self {
        Self(match &self.0 {
            Storage::Owned(values) => Storage::Owned(values.clone()),
            Storage::Shared(values) => Storage::Shared(Arc::clone(values)),
        })
    }
}

impl<T> fmt::Debug for IndexArray<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let storage = match &self.0 {
            Storage::Owned(_) => "owned",
            Storage::Shared(_) => "shared",
        };
        f.debug_struct("IndexArray")
            .field("len", &self.len())
            .field("storage", &storage)
            .finish()
    }
}
