# AGENTS.md

See `CLAUDE.md` for the purpose of this repository, the build commands and the conventions.

## Code review

Report defects that change what a user gets:
- wrong results, panics, data loss, races, and documented behaviour that is broken;
- coordinates that do not follow the documented convention: 1-based closed by default, 0-based half-open with `zero_based = true` (second argument of `depth()`) or `'strict'` (last argument of the range functions), see `README.md`;
- results that differ from the standard or the reference tool that a function follows. Quote the passage of the standard or the output of the tool;
- security problems: unsound `unsafe` code, reads outside a buffer, unbounded memory use from crafted input (coordinates, lengths, cache files), credentials or private paths in logs or errors.

When one function has a defect, check its siblings (other functions of the crate, the SQL and the Rust API, other readers of the same input) for the same one.

Say for each finding which input triggers it and what comes out wrong. Do not report style, naming or formatting.
