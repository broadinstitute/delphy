# Pseudoroot support in the WASM interface and delphy-web (root folding, step 2)

## Summary

Step 1 (plan 2026-11-24-01, committed) made the root of every `Summary_blob_tree` a pseudoroot
and added `Summary_blob_tree::pseudoroot_blobs`, `query_blob_set_sequence()`, and
`Blob_support_aggregator::{root_blob_counts, posterior_root_support_of(), rooty_blob_fingerprints()}`.
`delphy_ui` was adapted at the time.  This step exposes the new things through the WASM
interface and the delphy-web bindings, and adapts the one web consumer of summary trees
(`logSummaryBlobTree` in `poplarui.ts`).

Until this step lands the existing exports still compile and `delphy_derive_summary_blob_tree`
already produces pseudoroot trees (it picks up the default root threshold of 0.95), but nothing
on the web side can enumerate the pseudoroot blobs, and `logSummaryBlobTree` does not know that
the root's `getBlobOf()` is -1.

Repos: core (`/home/pat/lab/work/2024/05_May/delphy`, `tools/delphy_wasm.cpp`) and delphy-web
(`~/delphy-web`, branch `pv-poplar-261001`).  Two commits, one per repo.  Rule from the web
repo: every `delphy_wasm.cpp` change comes with the matching `delphy_api.ts` change, so
the commits should be made together and the web one should say which core commit it needs.

No backwards compatibility is kept (the only consumer of the changed export is
`pythia.deriveSummaryBlobTree`).

## Design

### 1. WASM exports (`tools/delphy_wasm.cpp`, section "Blob support aggregator and summary blob tree")

Changed:

* `delphy_derive_summary_blob_tree(ctx, aggregator, topology_blob_tree, posterior_support_threshold,
  root_support_threshold)`: new last parameter, passed through (the C++ defaults are not visible
  across the C ABI, so the TS side supplies the same defaults, 0.99 and 0.95).

New, aggregator:

* `delphy_blob_support_aggregator_get_posterior_root_support_of(ctx, aggregator, uint64_t fingerprint) -> double`.
  Same `static_assert` on `Blob_fingerprint` being `uint64_t` as its sibling.

New, the rooty fingerprints (the C ABI can't return a vector, so, like the other list-valued
queries, it is a count plus an nth getter; each call recomputes the sorted list, which costs
`O(r log r)` for `r` distinct root fingerprints, normally a handful, so this is fine):

* `delphy_blob_support_aggregator_get_num_rooty_blobs(ctx, aggregator, double root_support_threshold) -> int`
* `delphy_blob_support_aggregator_get_nth_rooty_blob_fingerprint(ctx, aggregator, double root_support_threshold, int n) -> uint64_t`
  (`.at(n)`, in decreasing order of root support; same `static_assert` as its siblings)

New, enumerating the pseudoroot blobs (indices into the topology blob tree, so everything one can
ask of a blob of that tree can be asked of them):

* `delphy_summary_blob_tree_get_num_pseudoroot_blobs(ctx, summary) -> int`
* `delphy_summary_blob_tree_get_nth_pseudoroot_blob(ctx, summary, n) -> Blob_index`  (`.at(n)`,
  pre-order)

New, the blob set sequence:

* `delphy_query_summary_blob_tree_pseudoroot_sequence(ctx, summary, const Phylo_tree& donor) -> Blob_set_sequence*`
  calls `query_blob_set_sequence(*summary.topology_tree, summary.pseudoroot_blobs, donor.ref_sequence)`.
  `donor` must be the `Phylo_tree` that the topology blob tree was derived from: a `Blob_tree`
  does not store a reference sequence, and `Delphy_context` has none.  Getting this wrong is not
  detectable cheaply (the reference sequence would just be that of another rooting of the same
  tree, giving wrong `ref_state`s and wrong omissions), so the doc comment says so loudly, and
  the TS side makes it hard to get wrong (section 2).  The export `CHECK`s that
  `donor.size() == summary.topology_tree->node_2_blob.size()`, which catches the grossest
  mix-ups (a different tree altogether) but not a different rooting of the same tree.  The set
  sequence is self-contained afterwards, like
  `Blob_sequence`, and may outlive the summary tree and donor.
* `delphy_blob_set_sequence_delete`
* Missing sites are **not** exposed, matching `delphy_blob_sequence_*`, which has no getter for
  them either (decision 3).
* Sites: `delphy_blob_set_sequence_get_num_sites`, `..._get_nth_site_site`,
  `..._get_nth_site_ref_state` (`Real_seq_letter`), `..._get_nth_site_states` (`Seq_letter`
  as its 4-bit mask, A=bit0 ... T=bit3, per `core/sequence.h`).

Each new export is `EMSCRIPTEN_KEEPALIVE extern "C" auto delphy_...(Delphy_context& /*ctx*/, ...)`
with `.at()` accessors, like its neighbours.  Update the comment block at the top of the section
(pseudoroot, and that a `Blob_set_sequence` is self-contained).

### 2. delphy-web bindings

`src/ts/pythia/delphy_api.ts`:

* Pointer alias `BlobSetSequencePtr`; raw function types in `delphyCoreRaw` and the matching
  `Module['_delphy_...']` bindings for each new export (each export needs both).
* `BlobSupportAggregator.getPosteriorRootSupportOf(fingerprint: bigint): number` and
  `getRootyBlobFingerprints(rootThreshold = 0.95): bigint[]` (each converted with
  `BigInt.asUintN(64, ...)`).
* `Delphy.deriveSummaryBlobTree(aggregator, topologyBlobTree, topologyPhyloTree, threshold = 0.99, rootThreshold = 0.95)`;
  same in `pythia.ts`.  The summary tree keeps references to the aggregator, the topology blob
  tree and the topology `PhyloTree`, none of which may be deleted while it is in use.
* `SummaryBlobTree`:
  * `getNumPseudorootBlobs()`, `getNthPseudorootBlob(n)`, `getPseudorootBlobs(): BlobIndex[]`.
  * `queryPseudorootSequence(): BlobSetSequence` (always deletes the raw object in a `finally`,
    like `queryBlobSequence`), using the donor `PhyloTree` kept from `deriveSummaryBlobTree`.
* Exported type `BlobSetSequence` (note `BlobSequence` is not exported; export both for
  `poplarui.ts`):

  ```ts
  type BlobSetSequenceSite = {
    refState: RealSeqLetter,
    states: number,  // Bitmask over A=1, C=2, G=4, T=8: the states taken by some blob in the set
  };
  type BlobSetSequence = {
    sites: Record<SiteIndex, BlobSetSequenceSite>,  // Only sites where some blob differs from the reference
  };
  ```

`src/ts/ui/poplar/poplarui.ts`, `logSummaryBlobTree`:

* Print the root specially (`blob == -1`: "pseudoroot of N donor blobs", its support is labelled
  as root support), instead of "blob [-1] in topology tree".
* After the tree, print the rooty fingerprints at the default threshold with their root supports,
  the pseudoroot blobs (indices and fingerprints, with their individual root supports from
  `aggregator.getPosteriorRootSupportOf`; the connectors and the donor's root blob show up as
  pseudoroot blobs that are not rooty), and the pseudoroot's blob set sequence (site, reference
  state, the states as letters).
* The `console.table` row for the root works unchanged (fingerprint 0, blob -1).
* The topology donor is already `numBaseTrees - 1`, so its `PhyloTree` is `mcc.getBaseTree(topologyIndex)`
  (the same object passed to `deriveBlobTree`).  `MccTree.getBaseTree()` wraps a pointer into the
  MCC tree (no `delete()`), so the MCC tree must outlive the summary tree; `logSummaryBlobTree`
  already holds `mcc` for its whole duration.

### 3. `delphy_ui`

Already adapted in step 1 (minimal).  Left for later, only if wanted: highlight the pseudoroot
blobs in the blob tree panel (their indices are the donor's), and print the blob set sequence.
Out of scope here unless the user asks.

## Verification

1. `cmake --build build/wasm-debug --target delphy -j$(nproc)` (and `wasm-release`) build.
2. `cd ~/delphy-web && npx tsc --noEmit -p .` is clean.
3. No change under `core/`, so the core test suite is unaffected; the WASM build is the compile
   check for the exports.
4. Smoke test by hand, in the browser: the user copies the WASM bundle
   (`build/wasm-release` -> `delphy-web/src/ts/delphy/delphy.{js,wasm}`) as usual, opens a run,
   and looks at the console output of `logSummaryBlobTree`: the root row is the pseudoroot, the
   pseudoroot blobs and root supports are printed, the root support is close to 1, and the
   blob set sequence is plausible (few sites, mostly 2-way unions).  I do not launch anything.

## Files changed

| Repo      | File                                  | Action | What |
|-----------|---------------------------------------|--------|------|
| core      | `tools/delphy_wasm.cpp`               | Modify | root threshold parameter; `get_posterior_root_support_of`; rooty fingerprint getters; pseudoroot blob getters; blob set sequence query, getters and `delete` |
| delphy-web| `src/ts/pythia/delphy_api.ts`         | Modify | raw types and bindings; `BlobSetSequence`; `SummaryBlobTree` getters and `queryPseudorootSequence`; aggregator root support; new `deriveSummaryBlobTree` parameters |
| delphy-web| `src/ts/pythia/pythia.ts`             | Modify | pass-through of the new parameters |
| delphy-web| `src/ts/ui/poplar/poplarui.ts`        | Modify | `logSummaryBlobTree` handles the pseudoroot |

## Decisions (made in review)

1. `deriveSummaryBlobTree` takes and keeps a reference to the donor `PhyloTree`, so
   `queryPseudorootSequence()` takes no argument and cannot be given the wrong tree.
2. The rooty fingerprints are exposed to JS (section 1 and 2 above).  The raw root counts are
   not: `getPosteriorRootSupportOf()` already gives the per-fingerprint root support.
3. No getter for missing sites on either sequence kind; nothing needs it yet.

## Order of work

1. WASM exports and a wasm-debug build.
2. TS bindings (`delphy_api.ts`, `pythia.ts`) and `tsc`.
3. `logSummaryBlobTree`.
4. wasm-release build, hand test, then the two commits (only when asked).
