#include <gtest/gtest.h>
#include <gmock/gmock.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <random>
#include <vector>

#include "safe_gamma_math.h"
#include "spr_study.h"
#include "phylo_tree_calc.h"

namespace delphy {

inline constexpr auto rA = Real_seq_letter::A;
inline constexpr auto rC = Real_seq_letter::C;
inline constexpr auto rG = Real_seq_letter::G;
inline constexpr auto rT = Real_seq_letter::T;

class Spr_study_test : public testing::Test {
 protected:
  //
  // The tree that we build:
  //
  // Time:             -1.0          0.0        1.0        2.0        3.0
  //                   
  //                                  +-- T0C -- a (CANN)
  //                                  |
  //                     +A2N- A0T ---+ x (TANN)
  //                     |            |
  // (AACA) A3N- C2A --+ r (AAAN)     +-------- A1G ------- b (TGNN)
  //                     |
  //                     +A1N--------A0T------- T0G ------------------ c (GNAN)
  // 

  Real_sequence ref_sequence{rA, rA, rC, rA};
  Phylo_tree tree{5};

  static constexpr Node_index r = 0;
  static constexpr Node_index x = 1;
  static constexpr Node_index a = 2;
  static constexpr Node_index b = 3;
  static constexpr Node_index c = 4;

  Spr_study_test() {
    tree.root = r;
    tree.ref_sequence = ref_sequence;

    tree.at(r).parent = k_no_node;
    tree.at(r).children = {x, c};
    tree.at(r).name = "r";
    tree.at(r).t_min = -std::numeric_limits<float>::max();
    tree.at(r).t_max = +std::numeric_limits<float>::max();
    tree.at(r).t = -1.0;
    tree.at(r).mutations = {Mutation{rC, 2, rA, -std::numeric_limits<double>::max()}};
    tree.at(r).missations = {{Missation{3, rA}}, ref_sequence};

    tree.at(x).parent = r;
    tree.at(x).children = {a, b};
    tree.at(x).name = "x";
    tree.at(x).t_min = -std::numeric_limits<float>::max();
    tree.at(x).t_max = +std::numeric_limits<float>::max();
    tree.at(x).t = 0.0;
    tree.at(x).mutations = {Mutation{rA, 0, rT, -0.5}};
    tree.at(x).missations = {{Missation{2, rA}}, ref_sequence};

    tree.at(a).parent = x;
    tree.at(a).children = {};
    tree.at(a).name = "a";
    tree.at(a).t = tree.at(a).t_min = tree.at(a).t_max = 1.0;
    tree.at(a).mutations = {Mutation{rT, 0, rC, 0.5}};

    tree.at(b).parent = x;
    tree.at(b).children = {};
    tree.at(b).name = "b";
    tree.at(b).t = tree.at(b).t_min = tree.at(b).t_max = 2.0;
    tree.at(b).mutations = {Mutation{rA, 1, rG, 1.0}};

    tree.at(c).parent = r;
    tree.at(c).children = {};
    tree.at(c).name = "c";
    tree.at(c).t = tree.at(c).t_min = tree.at(c).t_max = 3.0;
    tree.at(c).mutations = {Mutation{rA, 0, rT, 0.0}, Mutation{rT, 0, rG, 1.0}};
    tree.at(c).missations = {{Missation{1, rA}}, ref_sequence};

    assert_phylo_tree_integrity(tree);
  }
};

TEST_F(Spr_study_test, trivial_builder) {
  // No work => empty result
  auto builder = Spr_study_builder{tree, a, 5.0, Scratch_interval_set{}};

  EXPECT_THAT(builder.result, testing::IsEmpty());
}

TEST_F(Spr_study_test, full_spr_study_a) {
  // Start with a CANN attached at x
  auto site_deltas = calc_site_deltas_between(tree, x, a);
  auto missing_at_X = reconstruct_missing_sites_at(tree, a);

  auto t_X = 1.5;  // A little after 1.0 to include parts of lower branches
  
  auto builder = Spr_study_builder{tree, a, t_X, missing_at_X};
  builder.seed_fill_from(b, 0, std::move(site_deltas), true);

  EXPECT_THAT(builder.result, testing::UnorderedElementsAre(
      Candidate_region{.branch = b, .mut_idx = 1, .t_min = -0.5, .t_max =  1.0, .min_muts = 1},
      Candidate_region{.branch = b, .mut_idx = 2, .t_min =  1.0, .t_max =  1.5, .min_muts = 2},   // Note t_max != 2.0
      Candidate_region{.branch = b, .mut_idx = 0, .t_min = -1.0, .t_max = -0.5, .min_muts = 1},
      Candidate_region{.branch = r, .mut_idx = 1, .t_min = -std::numeric_limits<double>::max(), .t_max = -1.0, .min_muts = 1},
      Candidate_region{.branch = c, .mut_idx = 0, .t_min = -1.0, .t_max =  0.0, .min_muts = 1},
      Candidate_region{.branch = c, .mut_idx = 1, .t_min =  0.0, .t_max =  1.0, .min_muts = 1},
      Candidate_region{.branch = c, .mut_idx = 2, .t_min =  1.0, .t_max =  1.5, .min_muts = 1})); // Note t_max != 3.0
}

TEST_F(Spr_study_test, full_spr_study_a_no_root) {
  // Start with a CANN attached at x
  auto site_deltas = calc_site_deltas_between(tree, x, a);
  auto missing_at_X = reconstruct_missing_sites_at(tree, a);

  auto t_X = 1.5;  // A little after 1.0 to include parts of lower branches
  
  auto builder = Spr_study_builder{tree, a, t_X, missing_at_X};
  builder.seed_fill_from(b, 0, std::move(site_deltas), false);  // Don't allow regrafting above the root

  EXPECT_THAT(builder.result, testing::UnorderedElementsAre(
      Candidate_region{.branch = b, .mut_idx = 1, .t_min = -0.5, .t_max =  1.0, .min_muts = 1},
      Candidate_region{.branch = b, .mut_idx = 2, .t_min =  1.0, .t_max =  1.5, .min_muts = 2},   // Note t_max != 2.0
      Candidate_region{.branch = b, .mut_idx = 0, .t_min = -1.0, .t_max = -0.5, .min_muts = 1},
      //Candidate_region{.branch = r, .mut_idx = 1, .t_min = -std::numeric_limits<double>::max(), .t_max = -1.0, .min_muts = 1},
      Candidate_region{.branch = c, .mut_idx = 0, .t_min = -1.0, .t_max =  0.0, .min_muts = 1},
      Candidate_region{.branch = c, .mut_idx = 1, .t_min =  0.0, .t_max =  1.0, .min_muts = 1},
      Candidate_region{.branch = c, .mut_idx = 2, .t_min =  1.0, .t_max =  1.5, .min_muts = 1})); // Note t_max != 3.0
}

TEST_F(Spr_study_test, study_a_up_to_1_mut_away) {
  // Start with a CANN attached at x
  auto site_deltas = calc_site_deltas_between(tree, x, a);
  auto missing_at_X = reconstruct_missing_sites_at(tree, a);

  auto t_X = 1.5;  // A little after 1.0 to include parts of lower branches
  
  auto builder = Spr_study_builder{tree, a, t_X, missing_at_X};

  builder.max_muts_from_start = 1;
  
  builder.seed_fill_from(b, 0, std::move(site_deltas), true);

  EXPECT_THAT(builder.result, testing::UnorderedElementsAre(
      Candidate_region{.branch = b, .mut_idx = 1, .t_min = -0.5, .t_max =  1.0, .min_muts = 1},
      Candidate_region{.branch = b, .mut_idx = 2, .t_min =  1.0, .t_max =  1.5, .min_muts = 2},   // Note t_max != 2.0
      Candidate_region{.branch = b, .mut_idx = 0, .t_min = -1.0, .t_max = -0.5, .min_muts = 1},
      Candidate_region{.branch = r, .mut_idx = 1, .t_min = -std::numeric_limits<double>::max(), .t_max = -1.0, .min_muts = 1},
      Candidate_region{.branch = c, .mut_idx = 0, .t_min = -1.0, .t_max =  0.0, .min_muts = 1}));
      //Candidate_region{.branch = c, .mut_idx = 1, .t_min =  0.0, .t_max =  1.0, .min_muts = 1},
      //Candidate_region{.branch = c, .mut_idx = 2, .t_min =  1.0, .t_max =  1.5, .min_muts = 1})); // Note t_max != 3.0
}

TEST_F(Spr_study_test, full_spr_study_x) {
  // Start with a TANN attached upstream of c
  auto site_deltas = calc_site_deltas_between(tree, c, x);
  auto missing_at_X = reconstruct_missing_sites_at(tree, x);

  auto builder = Spr_study_builder{tree, x, tree.at(x).t, missing_at_X};
  builder.seed_fill_from(c, std::ssize(tree.at(c).mutations), std::move(site_deltas), true);

  EXPECT_THAT(builder.result, testing::UnorderedElementsAre(
      Candidate_region{.branch = c, .mut_idx = 3, .t_min = -std::numeric_limits<double>::max(), .t_max = 0.0, .min_muts = 1}));
}

TEST_F(Spr_study_test, full_spr_study_c) {
  // Start with a GNAN attached upstream of x
  auto site_deltas = calc_site_deltas_between(tree, x, c);
  auto missing_at_X = reconstruct_missing_sites_at(tree, c);

  auto builder = Spr_study_builder{tree, c, tree.at(c).t, missing_at_X};
  builder.seed_fill_from(x, std::ssize(tree.at(x).mutations), std::move(site_deltas), true);

  EXPECT_THAT(builder.result, testing::UnorderedElementsAre(
      Candidate_region{.branch = x, .mut_idx = 2, .t_min = -std::numeric_limits<double>::max(), .t_max = 0.0, .min_muts = 1},
      Candidate_region{.branch = b, .mut_idx = 0, .t_min =  0.0, .t_max =  1.0, .min_muts = 1},
      Candidate_region{.branch = b, .mut_idx = 1, .t_min =  1.0, .t_max =  2.0, .min_muts = 1},
      Candidate_region{.branch = a, .mut_idx = 0, .t_min =  0.0, .t_max =  0.5, .min_muts = 1},
      Candidate_region{.branch = a, .mut_idx = 1, .t_min =  0.5, .t_max =  1.0, .min_muts = 1}));
}

TEST_F(Spr_study_test, full_study_new_seq) {
  // Where should we attach a TAAN?  Start above the root (AAAN)
  auto site_deltas = Site_deltas{{
      site_deltas_entry(0, rA, rT)}};
  auto missing_at_X = Scratch_interval_set{{Site_interval{3, 4}}};

  auto t_X = 1.5;  // A little after 1.0 to include parts of lower branches
  
  auto builder = Spr_study_builder{tree, k_no_node, t_X, missing_at_X};

  builder.seed_fill_from(tree.root, std::ssize(tree.at_root().mutations), std::move(site_deltas), true);

  EXPECT_THAT(builder.result, testing::UnorderedElementsAre(
      Candidate_region{.branch = a, .mut_idx = 0, .t_min =  0.0, .t_max =  0.5, .min_muts = 0},
      Candidate_region{.branch = a, .mut_idx = 1, .t_min =  0.5, .t_max =  1.0, .min_muts = 1},
      Candidate_region{.branch = b, .mut_idx = 0, .t_min =  0.0, .t_max =  1.0, .min_muts = 0},
      Candidate_region{.branch = b, .mut_idx = 1, .t_min =  1.0, .t_max =  1.5, .min_muts = 1},   // Note t_max != 2.0
      Candidate_region{.branch = x, .mut_idx = 1, .t_min = -0.5, .t_max =  0.0, .min_muts = 0},
      Candidate_region{.branch = x, .mut_idx = 0, .t_min = -1.0, .t_max = -0.5, .min_muts = 1},
      Candidate_region{.branch = r, .mut_idx = 1, .t_min = -std::numeric_limits<double>::max(), .t_max = -1.0, .min_muts = 1},
      Candidate_region{.branch = c, .mut_idx = 0, .t_min = -1.0, .t_max =  0.0, .min_muts = 1},
      Candidate_region{.branch = c, .mut_idx = 1, .t_min =  0.0, .t_max =  1.0, .min_muts = 0},
      Candidate_region{.branch = c, .mut_idx = 2, .t_min =  1.0, .t_max =  1.5, .min_muts = 1})); // Note t_max != 3.0
}

// The density of a point above the root against an independent reference: the doubly truncated Gamma density in
// s = (t_X - t) + (t_S - t), normalized by the mass of [s_min, s_max] from Simpson's rule.  With a rate so high
// that Q(fm+1, lambda_X f s_min) underflows, the region's weight and this density stay finite.
TEST_F(Spr_study_test, density_above_the_root_matches_an_independent_reference) {
  auto reference_log_mass = [](double a, double x_min, double x_max) {
    auto top = std::min(x_max, x_min + 400.0);
    auto n = 400000;
    auto h = (top - x_min) / n;
    auto g = [&](double y) { return std::exp((a - 1.0) * std::log(y / x_min) - (y - x_min)); };
    auto sum = g(x_min) + g(top);
    for (auto i = 1; i != n; ++i) { sum += (i % 2 == 1 ? 4.0 : 2.0) * g(x_min + i * h); }
    return std::log(sum * h / 3.0) + (a - 1.0) * std::log(x_min) - x_min - std::lgamma(a);
  };

  // 2: the whole calculation is representable; 374: the mass of the region is subnormal, so the difference of
  // the two Q values has lost most of its bits; 400: that difference underflows to zero
  for (auto lambda_X : {2.0, 374.0, 400.0}) {
    SCOPED_TRACE(lambda_X);
    auto site_deltas = calc_site_deltas_between(tree, x, a);
    auto missing_at_X = reconstruct_missing_sites_at(tree, a);
    auto t_X = 1.5;
    auto t_max_tip = 3.0;
    auto builder = Spr_study_builder{tree, a, t_X, missing_at_X};
    builder.seed_fill_from(b, 0, std::move(site_deltas), true);
    auto f = 0.8;
    auto study = Spr_study{std::move(builder), lambda_X, f, t_X, t_max_tip};

    auto root_region = -1;
    for (auto i = 0; i != std::ssize(study.candidate_regions); ++i) {
      if (study.candidate_regions[i].is_above_root()) { root_region = i; }
    }
    ASSERT_NE(root_region, -1);
    const auto& region = study.candidate_regions[root_region];
    ASSERT_EQ(region.branch, r);
    EXPECT_TRUE(std::isfinite(region.log_W_over_Wmax));

    auto t = -2.0;
    auto t_S = tree.at(r).t;
    auto s = (t_X - t) + (t_S - t);
    auto s_min = std::abs(t_X - t_S);
    auto s_max = s_min + 20.0 * (t_max_tip - std::min(t_X, t_S));
    auto a_shape = f * region.min_muts + 1;
    auto log_p_region = region.log_W_over_Wmax - std::log(study.sum_W_over_Wmax);
    // p(t | R) = 2 p(s | R), with p(s | R) the Gamma(a_shape, lambda_X f) density truncated to [s_min, s_max]
    auto expected = log_p_region + std::numbers::ln2 + std::log(lambda_X * f) +
        (a_shape - 1) * std::log(lambda_X * f * s) - lambda_X * f * s - std::lgamma(a_shape) -
        reference_log_mass(a_shape, lambda_X * f * s_min, lambda_X * f * s_max);
    auto actual = study.log_alpha_in_region(root_region, t);
    EXPECT_TRUE(std::isfinite(actual));
    EXPECT_NEAR(actual, expected, 1e-8 * std::abs(expected));
  }
}

// The above-root time draw must follow the density the MH ratio scores it with, including where the region's
// mass is subnormal: the empirical distribution function of the draws against that density's integral, from the
// same reference, within 4.5 binomial standard deviations.
TEST_F(Spr_study_test, above_root_draws_follow_the_density_in_the_subnormal_band) {
  auto reference_log_mass = [](double a, double x_min, double x_max) {
    auto top = std::min(x_max, x_min + 400.0);
    auto n = 400000;
    auto h = (top - x_min) / n;
    auto g = [&](double y) { return std::exp((a - 1.0) * std::log(y / x_min) - (y - x_min)); };
    auto sum = g(x_min) + g(top);
    for (auto i = 1; i != n; ++i) { sum += (i % 2 == 1 ? 4.0 : 2.0) * g(x_min + i * h); }
    return std::log(sum * h / 3.0) + (a - 1.0) * std::log(x_min) - x_min - std::lgamma(a);
  };

  auto lambda_X = 374.0;
  auto f = 0.8;
  auto t_X = 1.5;
  auto t_max_tip = 3.0;
  auto site_deltas = calc_site_deltas_between(tree, x, a);
  auto missing_at_X = reconstruct_missing_sites_at(tree, a);
  auto builder = Spr_study_builder{tree, a, t_X, missing_at_X};
  builder.seed_fill_from(b, 0, std::move(site_deltas), true);
  auto study = Spr_study{std::move(builder), lambda_X, f, t_X, t_max_tip};

  auto root_region = -1;
  for (auto i = 0; i != std::ssize(study.candidate_regions); ++i) {
    if (study.candidate_regions[i].is_above_root()) { root_region = i; }
  }
  ASSERT_NE(root_region, -1);
  const auto& region = study.candidate_regions[root_region];
  auto t_S = tree.at(r).t;
  auto s_min = std::abs(t_X - t_S);
  auto s_max = s_min + 20.0 * (t_max_tip - std::min(t_X, t_S));
  auto a_shape = f * region.min_muts + 1;
  auto rate = lambda_X * f;
  auto Q = safe_gamma_q(a_shape, rate * s_min);
  ASSERT_GE(Q, 0.0);  // Some platforms flush subnormal values to zero.
  ASSERT_LT(Q, std::numeric_limits<double>::min());

  auto bitgen = std::mt19937{3};
  constexpr auto n = 20000;
  auto draws = std::vector<double>{};
  for (auto i = 0; i != n; ++i) {
    auto t = study.pick_time_in_region(root_region, bitgen);
    ASSERT_LE(t, region.t_max);
    draws.push_back(t);
  }
  auto total = reference_log_mass(a_shape, rate * s_min, rate * s_max);
  // In this tail the typical excess above s_min is about 1 / rate.
  // Test the bulk of the conditional distribution as well as its upper tail.
  for (auto d : {0.1, 0.5, 1.0, 2.0, 4.0}) {
    auto s_cut = s_min + d / rate;
    auto t_cut = 0.5 * (t_X + t_S - s_cut);  // s decreases as t increases
    auto p = std::exp(reference_log_mass(a_shape, rate * s_min, rate * s_cut) - total);
    auto above = std::ranges::count_if(draws, [&](double t) { return t >= t_cut; });
    EXPECT_NEAR(static_cast<double>(above) / n, p, 4.5 * std::sqrt(p * (1 - p) / n)) << "s_cut " << s_cut;
  }
}

}  // namespace delphy
