# Root folding for summary blob trees

## Summary

The root blob of a posterior tree oscillates between samples, so the root blob of a single
topology-donating `Blob_tree` (the "donor") is often a low-support blob, and the current summary
tree (which always keeps the donor's root blob) has an arbitrary-looking top.  This plan finishes
the job left as the root-folding TODO in `core/poplar.h`.

Terminology, used consistently below:

* A **root blob** is the blob in root position in a particular blob tree (every blob tree has
  exactly one).
* The **root support** of a fingerprint is the fraction of the blob trees seen so far in which
  the root blob has that fingerprint: the "probability of being in root position".
* The **rooty blobs** are the members of the smallest set of fingerprints whose root supports
  add up to at least a threshold (a new parameter, default 95%): sort the fingerprints by
  decreasing root support and take the shortest prefix whose cumulative sum reaches the
  threshold.  Whether a fingerprint is rooty is a property of the posterior as a whole, not of any
  one blob tree.
* The **pseudoroot** is the root node of every summary blob tree.  It stands for several donor
  blobs at once, the **pseudoroot blobs**: the minimal spanning tree (MST) in the donor that
  connects the rooty blobs present in the donor **together with the donor's own root blob**.
  Including the donor's root blob makes the algorithm definite: the MST always exists, and its top
  is always the donor's root blob.  The pseudoroot's children in the summary tree are the kept
  blobs closest to the MST.

What this adds:

* The aggregator also records root counts, giving root supports and the rooty fingerprints.
* `derive_summary_blob_tree()` folds the pseudoroot blobs into the pseudoroot at the top of the
  summary tree.  The root of a summary blob tree is **always** a pseudoroot, even if it stands for
  a single blob.
* The pseudoroot has no fingerprint or sequence like the other summary blobs.  Instead, the donor
  blobs that make it up are enumerable, its support is the sum of their root supports, and a
  separate "blob set sequence" interface gives the union of their sequences.

The core changes are confined to `core/poplar.{h,cpp}` and `tests/poplar_tests.cpp`.  The
existing consumers of summary trees (the WASM export, `delphy-web`'s `logSummaryBlobTree`, and
`delphy_ui`) are the only ones, and are adapted in a separate second step; the "Impact outside
poplar" section has the details.  No backwards compatibility is preserved.

## Background

* A blob tree is rooted where its `Phylo_tree` is rooted, but its blobs are really nodes of an
  unrooted tree: when the root moves along a path of the underlying topology, the blobs along
  that path keep their fingerprints (give or take the ones at the root itself) and only the
  parent/child directions change.  The posterior therefore has a small cloud of rooty blobs that
  take turns being the root blob, plus an otherwise stable set of blobs hanging off that cloud.
* **The donor's root blob is always among the pseudoroot blobs.**  Usually it is itself rooty, or
  sits inside the cloud of rooty blobs, so adding it changes nothing.  In the rare case that it
  is outside the cloud (or no rooty blob is present in the donor at all), the path between it and
  the cloud is folded into the pseudoroot too (those connectors count as pseudoroot blobs
  whatever their own supports are).  A consequence is that the top of the MST is always the
  donor's root blob, so the donor's orientation is kept everywhere: no re-rooting is needed, and
  every blob outside the MST is below it.
* The existing summary derivation (keep blobs with support >= threshold, earliest per
  fingerprint, children attach to the nearest kept ancestor) stays as the last phase, run with
  the pseudoroot as the root.
* Sequences use `Seq_letter` (`core/sequence.h`): a 4-bit mask over A, C, G, T, so that, e.g.,
  `A|G` is R, and `A|C|G|T` is N.  `to_char()` gives the IUPAC code.

## Design

### 1. Root supports in the aggregator

```cpp
struct Blob_support_aggregator {
  int num_blob_trees = 0;
  absl::flat_hash_map<Blob_fingerprint, int> blob_tree_counts;
  absl::flat_hash_map<Blob_fingerprint, int> root_blob_counts;  // NEW: # blob trees whose root blob has this fingerprint

  auto add_blob_tree(const Blob_tree& blob_tree) -> void;  // also bumps root_blob_counts[root blob's fingerprint]

  // Fraction of blob trees whose root blob has this fingerprint (0 if never seen).  Requires >= 1 blob tree.
  auto posterior_root_support_of(Blob_fingerprint fingerprint) const -> double;

  // Fingerprints of the rooty blobs: the smallest set of fingerprints that account for at least `root_support_threshold`
  // of the root positions, in decreasing order of root support (ties broken by increasing fingerprint, to be
  // deterministic).  Threshold 0 gives the empty set.  Requires >= 1 blob tree and a threshold in [0, 1].
  auto rooty_blob_fingerprints(double root_support_threshold) const -> std::vector<Blob_fingerprint>;
};
```

A blob tree has exactly one root blob, so a fingerprint's root count is automatically once per
tree, even if the same fingerprint also appears in non-root blobs.  `rooty_blob_fingerprints()`
sorts the (fingerprint, count) pairs and walks them accumulating the **integer** count, stopping
at the first prefix with `cumulative_count / num_blob_trees >= threshold` (a single division, so
`>=` is exact for cases like 19/20 vs 0.95).  Cost: `O(r log r)` for `r` distinct root
fingerprints, normally tiny.  Both new functions are public so the UI can later show root
supports.

### 2. The pseudoroot blobs of a donor

Given the aggregator, a donor `Blob_tree` and a root support threshold:

Compute `rooty = aggregator.rooty_blob_fingerprints(threshold)` and put it in a hash set.  The
**blobs to connect** are the donor's root blob and the **first** blob in pre-order with each rooty
fingerprint (consistent with the earliest-wins rule for repeated fingerprints; this matters only
if a rooty fingerprint repeats within the donor, which is rare).  Because the donor's root blob is
among them, the top of the MST is always the donor's root blob, so the MST of the blobs to connect
is the union of the root-ward paths from each of them.  That gives a single pass with one
`Blob_vector<bool>` (`in_mst`):

1. Mark the donor's root blob.
2. Visit the donor in pre-order.  At the first blob with each rooty fingerprint (an "unseen" set
   from which fingerprints are erased as they are found), mark that blob and climb its parent
   chain, marking each ancestor, until reaching an already-marked blob.  Each blob is marked at
   most once, so the whole pass is linear.

The visiting order does not matter for the marks themselves; pre-order is there only to pick the
first blob among repeated fingerprints.  An empty rooty set (threshold 0, or no rooty blob
present in the donor) gives an MST of just the donor's root blob, with no special case.

The MST blobs, listed in pre-order, are the **pseudoroot blobs**.

### 3. The summary tree

```cpp
struct Summary_blob_node : public Nary_node {
  Blob_index blob;  // Corresponding blob in the donor, or k_no_blob for the pseudoroot
  ...
};

struct Summary_blob_tree : public Tree<Summary_blob_node> {
  ...
  double root_support_threshold = 0.0;
  std::vector<Blob_index> pseudoroot_blobs;  // NEW: the donor blobs folded into the pseudoroot (section 2), in pre-order
};

auto derive_summary_blob_tree(
    const Blob_support_aggregator& support_aggregator,
    const Blob_tree& topology_tree,
    double posterior_support_threshold = 0.99,
    double root_support_threshold = 0.95)
    -> Summary_blob_tree;
```

(The defaults live in the declaration; the existing `k_default_summary_blob_support_threshold`
constant is gone.)

**Shape of the result.**  The root of the summary tree is always the pseudoroot: a node with
`blob == k_no_blob`, the only such node.  `pseudoroot_blobs` lists the donor blobs it stands for
(one or more).  Consumers that walk the summary tree special-case the root anyway, so there is no
separate `is_pseudoroot()`.

**Queries on the pseudoroot never fail**, so consumers that walk every summary node keep working:

* `fingerprint_of(root)` returns `k_empty_blob_fingerprint`, an obviously rogue value (no
  fingerprint is calculated for a pseudoroot: nobody needs to match one across summary trees).
* `posterior_support_of(root)` is the **sum of the root supports of the distinct fingerprints of
  the blobs in `pseudoroot_blobs`**: the fraction of blob trees whose root blob is one of the
  pseudoroot blobs.  (Distinct fingerprints, so a repeated fingerprint is not double-counted:
  this can in principle happen, since the donor's root blob and the connector blobs are not
  deduplicated by fingerprint, but it is rare.  The integer counts are summed and divided once.)
  This is deliberately a different kind of quantity from the support of the other nodes (the
  fraction of trees that contain the blob), and is close to 1 for a well-determined root.
* The node's `blob` is `k_no_blob`.  A consumer that needs the blobs behind the pseudoroot
  enumerates `pseudoroot_blobs`: they are blob indices in the donor, so everything a consumer can
  ask of any donor blob (fingerprint, `query_blob_sequence()`, members, seeds, ...) can be asked
  of each of them.  No per-blob accessors on the summary tree are needed.

### 4. Deriving the summary tree

1. Find the pseudoroot blobs as in section 2.
2. **Orientation.**  Unchanged from the donor: since the MST contains the donor's root blob, every
   blob outside the MST already points away from it.  No re-rooting and no scratch tree: the
   pseudoroot node is created first (with `blob == k_no_blob`) and becomes the summary root.
3. **Compaction.**  One `traversal()` of the donor (traversal, not recursion: blob trees can be
   very deep) with `cur_summary_blob` starting at the pseudoroot.  On entering a blob: if it is in
   the MST it is appended to `pseudoroot_blobs` (so they come out in pre-order) and is not kept
   individually; otherwise it is kept if its support reaches the threshold and its fingerprint is
   not taken yet.  The fingerprints of all MST blobs are marked as taken up front (so one blob per
   fingerprint holds for the whole summary tree, the pseudoroot blobs included).  A kept blob
   attaches to `cur_summary_blob`, which is the nearest kept ancestor or the pseudoroot (in
   particular while visiting below MST blobs).  On leaving a blob, `cur_summary_blob` goes back to
   its parent if `summary.at(cur_summary_blob).blob == blob`; this is unambiguous because every
   summary node records a distinct blob except the pseudoroot, whose blob is `k_no_blob`.

Cost: all linear in the size of the donor, plus the sort of the root fingerprints.

### 5. The blob set sequence

The pseudoroot is an amalgam of several blobs, so, unlike every other summary blob, it has no
single sequence.  Rather than squeezing it into `Blob_sequence` (whose ambiguities are two-state,
and mean "the true state is one of these, with little/no information on which"), there is a "blob set
sequence" for a *set* of blobs, in the same sparse, reference-relative style as `Blob_sequence`,
with `Seq_letter` expressing the ambiguity at each site that differs from the reference:

```cpp
// At `site`, the states taken by any of the blobs in a set of blobs
struct Blob_set_sequence_site {
  Site_index site;
  Real_seq_letter ref_state;  // State in the reference sequence
  Seq_letter states;          // Union of the states of the blobs at this site: 1 to 4 bases (see Background)
};
struct Blob_set_sequence {
  Interval_set<> missing_sites;                 // Sites missing in the whole tree, as in Blob_sequence
  std::vector<Blob_set_sequence_site> sites;    // Sorted by site; only sites where `states != ref_state`
};

// Union of the sequences of `blobs` (all in `blob_tree`, at least one).  Sites where every blob has the reference state
// are omitted.
auto query_blob_set_sequence(
    const Blob_tree& blob_tree,
    std::span<const Blob_index> blobs,
    const Real_sequence& ref_sequence)
    -> Blob_set_sequence;
```

* The pseudoroot's blob set sequence is
  `query_blob_set_sequence(*topology_tree, summary.pseudoroot_blobs, ref_sequence)`.  Because the
  function takes any set of blobs, it needs no knowledge of summary trees.  Sites that are not
  listed (and not missing) have the reference state in every blob.
* `states` has a bit for every state taken by some blob at that site, including the reference
  state if some blob has it, and counting both states of an ambiguous blob.  One bit therefore
  means all the blobs share a (non-reference) state; more bits mean they differ.  The meaning is
  "some blob in the set takes this state", **not** "the state is unresolved", and no claim is made
  that the states have comparable posterior support.  (Even in ordinary blob sequences the supports
  of the alternatives are not equal, but they are typically within an order of magnitude of each
  other.)  There are no weights.
* **Computing it** is deliberately the straightforward way, since speed does not matter here: run
  `query_blob_sequence()` on each blob; let `T` be the set of sites touched (by a mutation or an
  ambiguity) in any of the results; then, for every blob and every site in `T`, or-in that blob's
  state there (the mutation's `to_state`, or both states of the ambiguity), or the reference
  state if that blob does not touch the site.  Sites whose union is just the reference state are
  dropped (a mutation and its reversal).  `missing_sites` is the same for all blobs of a blob
  tree, so it is copied from any of them.
* No fingerprint is calculated for a blob set sequence.

### 6. Housekeeping in `poplar.h`

The header comments on `Blob_support_aggregator` and `derive_summary_blob_tree()` get the
root-support, rooty-blob and pseudoroot explanation.  The root-folding TODO in `poplar.h` is
removed.  The summary tree's "root is always kept" wording becomes "the root is always the
pseudoroot".  (`k_no_blob` already exists.)

## Impact outside poplar

Core, aggregator and tests need nothing outside `poplar.{h,cpp}` and `poplar_tests.cpp`, but the
summary tree's root is now always a pseudoroot, so the few existing consumers (the only ones)
must be adapted, in a separate step 2:

* `tools/delphy_wasm.cpp`: `delphy_derive_summary_blob_tree` gains the root support threshold
  parameter.  Since pseudoroot queries never fail, the existing getters keep working on the root
  (`get_fingerprint_of` -> 0, `get_posterior_support_of` -> the root support, `get_blob_of` -> -1).
  New exports: `get_num_pseudoroot_blobs` / `get_nth_pseudoroot_blob` (enumerate the pseudoroot
  blobs in the donor blob tree); `query_blob_set_sequence` (taking the summary tree and the
  `Phylo_tree` the donor was derived from, whose `ref_sequence` is the reference sequence: a
  `Blob_tree` does not store one, and `Delphy_context` has none; the caller keeps that tree alive)
  with a `Blob_set_sequence` object whose getters mirror the blob
  sequence ones (missing sites; number of sites; nth site, reference state and `states` bitmask)
  plus `delete`; and the aggregator's `get_posterior_root_support_of`.
* `delphy-web`: `delphy_api.ts` / `pythia.ts` mirror those; `logSummaryBlobTree` in `poplarui.ts`
  handles the root (its `getBlobOf()` is -1) and prints its pseudoroot blobs and blob set sequence.
* `tools/delphy_ui.cpp`: **done** (minimal adaptation, so the result can be smoke tested).
  `make_summary_blob_view` maps every pseudoroot blob to the pseudoroot when looking for the
  summary blob that contains the first tip (depth is measured from there), and draws the
  pseudoroot as a larger black node (its rogue fingerprint 0 is not fed to `blob_color`) starting
  at the earliest `blob_start_time` among the pseudoroot blobs; `render_all` shows a line
  "Pseudoroot: N blobs (root support X%)".  Still open: highlighting the pseudoroot blobs in the
  blob tree panel, and showing the blob set sequence.

## Tests (`tests/poplar_tests.cpp`)

Same conventions as the summary-tree tests (plan 2026-11-20-02): blob trees are derived from
fixture `Phylo_tree`s; variants keep tip sequences and change only histories (here, mostly where
the root sits); expected fingerprints and sequences are written out explicitly (`seq_fingerprint`
and the like); blobs are looked up with `node_2_blob` / `branch_2_blob`; summary node indices are
never asserted.  The existing summary tests are updated for the new shape of the root (a
pseudoroot standing for the donor's root blob, where nothing is folded).

**New fixture: `Poplar_root_test`** (implemented).  One unrooted 5-tip, 1-site chain built with
three rootings, `rooted_in_AC()`, `rooted_in_C()` and `rooted_in_CG()` (reference sequences A, C
and G respectively; tip sequences unchanged), where the names are the blobs that end up at the
root.  A dump of the derived blob trees showed that, when the root sits on a branch with a single
mutation, the root blob is the ambiguous blob itself, so the three rootings give three
consecutive blobs `B_AC`, `B_C`, `B_CG` along a chain `{a, ac, c, cg, g}` (`chain_of(blob_tree)`
finds them with `node_2_blob` / `branch_2_blob`); fingerprints are absolute, so they match across
rootings even though the reference sequences differ.  A precondition test
(`blob_trees_of_all_rootings`) asserts this structure, and the tests that follow rely on it.  The
adjacent-oscillation, connector and far-donor cases all come from this one fixture (adjacent
`B_AC`/`B_C`; connector `B_C` between `B_AC` and `B_CG`; a donor rooted at `B_AC` with `B_CG`
rooty is far from it).

**Aggregator**

1. One blob tree: the root blob's fingerprint has root count 1 and root support 1; every other
   fingerprint, seen or unseen, has root support 0.
2. A mix of rootings (e.g., 3 x root position A, 1 x position B): root supports 0.75 and 0.25,
   and sum to 1.
3. A fingerprint that is both the root blob and a non-root blob (reversal fixture, if the root
   is on the reversal's far side; otherwise a purpose-built variant) counts once for root and once
   for `blob_tree_counts`.
4. `rooty_blob_fingerprints()`: threshold 0 -> empty; threshold 1 -> every fingerprint that was
   ever at the root; intermediate thresholds give the minimal prefix, with `>=` semantics
   (cumulative exactly equal to the threshold stops there); decreasing order; **ties** broken by
   increasing fingerprint; the result is independent of the order the blob trees were added.

**Summary tree**

5. **Stable root** (all blob trees with the same root blob): the pseudoroot has
   `pseudoroot_blobs == {donor root blob}`, `posterior_support_of(root) == 1`, and its children
   are exactly what the root blob's kept children were in the old summary.
6. **Threshold 0:** the rooty set is empty, so `pseudoroot_blobs == {donor root blob}` whatever the
   aggregator holds.
7. **Oscillating root** between two adjacent blobs (A, B at 50/50, default 0.95 threshold, donor
   rooted at A): `pseudoroot_blobs == {A, B}`, `posterior_support_of(root) == 1`,
   `fingerprint_of(root) == k_empty_blob_fingerprint`, the pseudoroot's children are the kept
   blobs adjacent to {A, B}, and no other node has `blob == k_no_blob`.
8. **Connector blobs are folded** (rooty A and C, with B in between never at the root):
   `pseudoroot_blobs == {A, B, C}` in pre-order; `posterior_support_of(root)` is A's plus C's root
   support (B contributes 0).  With a repeated fingerprint among the pseudoroot blobs (reversal
   fixture), its root support is counted once.
9. **The donor's root blob is always a pseudoroot blob:** a donor whose root blob is *not* rooty
   (aggregator mostly filled with other rootings, donor from a rarer one, precondition asserted)
   and not adjacent to a rooty blob: `pseudoroot_blobs` contains the donor's root blob, the rooty
   blobs present in the donor, and the connectors between them; the pseudoroot's children are the
   kept blobs adjacent to that MST.
10. **Rooty blob absent from the donor:** a rooty fingerprint that the donor lacks is ignored
    (precondition asserted); if it was the only rooty fingerprint, `pseudoroot_blobs` is just the
    donor's root blob, as for threshold 0.
11. **Orientation is preserved:** each parent/child pair in the summary tree has the same
    direction as in the donor (the parent is an ancestor in the donor), and the pseudoroot's
    children are in donor pre-order.
12. **Usual case, different donors:** for donors from different rootings whose root blobs are all
    rooty, the pseudoroot folds the same set of fingerprints (`pseudoroot_blobs` as a set of
    fingerprints), and the kept blobs outside the MST are the same.
13. **Repeated fingerprints** (reversal fixture): a rooty fingerprint that occurs twice in the
    donor uses the earlier blob for the MST; the pseudoroot blobs' fingerprints are not kept again
    elsewhere.
14. **Invariants** (extend `expect_summary_blob_tree_invariants`): the root, and only the root, has
    `blob == k_no_blob`; `pseudoroot_blobs` is a connected subtree of the donor containing its
    root blob (each, apart from the root blob, has its donor parent in `pseudoroot_blobs`);
    fingerprints are distinct across non-root summary nodes and `pseudoroot_blobs`; each non-root
    summary node's parent is its nearest kept ancestor in the donor, or the pseudoroot if there
    is none outside the MST; `assert_tree_integrity()` holds.
15. **Threshold interplay:** vary `posterior_support_threshold` (0, intermediate, 1): non-root
    behaviour is unchanged from the previous summary tree's, except that the pseudoroot blobs
    never appear as ordinary nodes.

**Blob set sequence**

16. **Explicit expectations** for the oscillating-root fixture (test 7): the expected
    `Blob_set_sequence` is written out by hand as `{site, ref_state, states}` triples (e.g., a site
    mutated in B only gives `ref | mutated` as a 2-way union; a site where an ambiguous blob
    contributes two states and another blob the reference gives a 3-way union).  A 4-way site
    needs a purpose-built variant (precondition asserted); **not written**, since the fixtures
    have no T.
17. **One-blob set:** the blob set sequence of a single blob is that blob's `query_blob_sequence()`
    with each ambiguity's two states or-ed together.  A set containing a mutation and its
    reversal drops that site.
18. **Cross-check with `query_blob_sequence()`** on every fixture, for the pseudoroot blobs:
    site by site, `states` is the or of the individual blobs' states (written independently of the
    implementation, from `Blob_sequence`s), including `missing_sites`.

An empty aggregator is still a `CHECK` failure; not worth a death test.

**Where the tests ended up** (names in `tests/poplar_tests.cpp`; the numbering above is the
original plan, and some cases were merged):

* Aggregator (1-4): `aggregator_one_blob_tree_root_support`, `aggregator_root_supports`,
  `aggregator_root_fingerprint_that_is_also_a_non_root_fingerprint`,
  `aggregator_rooty_blob_fingerprints`.
* Summary (5-13, 15): `summary_with_stable_root`, `summary_without_rooty_blobs`,
  `summary_folds_adjacent_rooty_blobs_into_the_pseudoroot`,
  `summary_folds_connector_blobs_into_the_pseudoroot`,
  `summary_always_folds_the_donors_root_blob_even_if_it_is_far_from_the_rooty_blobs`,
  `summary_pseudoroot_stands_for_the_donors_root_blob_even_if_it_is_not_rooty`,
  `summary_folds_the_same_blobs_from_different_donors`; the existing summary tests were adapted
  (their first node is now `k_no_blob`; `expect_summary_mirrors_topology` requires
  `pseudoroot_blobs == {topology.root}`).
* Invariants (14): folded into `expect_summary_blob_tree_invariants`, which also checks that
  `pseudoroot_blobs` is connected and in pre-order, that the pseudoroot's support equals the sum
  of the distinct root supports, and that kept fingerprints are distinct from the pseudoroot
  blobs' fingerprints.
* Blob set sequence (16-18): `blob_set_sequences_are_unions_of_blob_sequences` (all fixtures, via
  `expect_blob_set_sequence_is_union_of_blob_sequences`), `blob_set_sequence_explicit_expectations`,
  `blob_set_sequence_of_a_mutation_and_its_reversal`, `blob_set_sequence_reports_missing_sites`.

## Files changed

| File                       | Action | What |
|----------------------------|--------|------|
| `core/poplar.h`            | Modify | `root_blob_counts`, `posterior_root_support_of()`, `rooty_blob_fingerprints()`, `Summary_blob_tree::{root_support_threshold, pseudoroot_blobs}` (and pseudoroot-aware `fingerprint_of()` / `posterior_support_of()`), `Blob_set_sequence` and `query_blob_set_sequence()`, new `derive_summary_blob_tree()` parameter and documentation (defaults in the declaration, no constants); remove the root-folding TODO |
| `core/poplar.cpp`          | Modify | Implement them (rooty set, MST including the donor's root blob, compaction below the pseudoroot, blob set sequence) |
| `tests/poplar_tests.cpp`   | Modify | `Poplar_root_test` fixture and the tests above; existing summary tests updated for the pseudoroot |

Follow-up (step 2, separate commit): `tools/delphy_wasm.cpp`, `delphy-web` bindings and
`logSummaryBlobTree`, `tools/delphy_ui.cpp`, as described in "Impact outside poplar".

## Verification

Status: items 1 (full debug suite: 398 tests; Poplar tests in release: 48) and the `delphy_ui`
build are done; the user ran the `delphy_ui` smoke test and the real-data check (item 2) by hand.

1. Build and run the full unit test suite (debug) and the Poplar tests in the release build.
2. Real-data check with the throwaway-test recipe (Ebola, then Lemieux): after N samples, report
   the size of the rooty set at 95%, the number of pseudoroot blobs, and how often the donor's
   root blob is not rooty; check that summaries derived from several different recent donors
   agree (same pseudoroot blob fingerprints and same kept blobs outside the MST, as in test 12) at
   the default thresholds.  That tells us root folding does what we want on real posteriors.
3. `wasm-debug` and the `delphy-web` type-check still build after step 1 only if the existing
   consumers compile unchanged (the signature change is source compatible, since the new
   parameter has a default), but they are not expected to behave correctly with a pseudoroot
   until step 2.  (`delphy_ui` was adapted early; see "Impact outside poplar".)

## Decisions (all made in review)

1. **The donor's root blob is always added to the set of blobs the MST connects:** the algorithm
   is definite, orientation is kept, no re-rooting and no fallback case.  The cost is that when
   the donor's root blob is outside the rooty cloud, the connectors between them are folded too,
   so the pseudoroot can be larger for that donor, and summaries from different donors can differ
   in what they fold.
2. **Pseudoroot queries:** the fingerprint is `k_empty_blob_fingerprint`, the support is the sum of
   the pseudoroot blobs' root supports (a different meaning from the other nodes' support, which
   is fine), the constituent blobs are enumerated through `pseudoroot_blobs`, and the sequence is
   a separate `Blob_set_sequence` interface (a union of the blobs' states as `Seq_letter`s, no
   fingerprint, no weights).  Nothing `CHECK`-fails on a pseudoroot, and there is no
   `is_pseudoroot()`: it is the root.
3. **The root is always a pseudoroot, even for a single pseudoroot blob.**  Uniform shape; no
   attempt to preserve the previous behaviour (nobody relies on it yet).
4. **Default 0.95 for the root support threshold**, no opt-out; consumers are adapted in step 2.
5. **Repeated rooty fingerprints in the donor** use the first blob in pre-order.
6. **Sparse `Blob_set_sequence`** (only sites that differ from the reference, like `Blob_sequence`)
   rather than a full-length `Sequence`; a consumer that wants the latter expands it against the
   reference sequence.

## Order of work and status

1. Aggregator root counts, `rooty_blob_fingerprints()` and their tests.  (Done.)
2. Rooty blob finding, the MST and the pseudoroot in `derive_summary_blob_tree()`, updating the
   existing summary tests for the pseudoroot, then the stable-root, oscillating-root and
   donor-root-outside-the-cloud tests.  (Done.)
3. `query_blob_set_sequence()` and its tests.  (Done.)
4. Full test suite, minimal `delphy_ui` adaptation, smoke test, real-data check.  (Done; not yet
   committed.)
5. Step 2: WASM, delphy-web and the rest of the `delphy_ui` adaptation.  (Open.)
