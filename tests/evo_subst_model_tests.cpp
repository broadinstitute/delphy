#include "gtest/gtest.h"
#include "gmock/gmock.h"

#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "evo_hky.h"
#include "evo_subst_model.h"

namespace delphy {

namespace {

using enum Real_seq_letter;

using Mat = std::array<std::array<long double, 4>, 4>;

auto mat_mul(const Mat& x, const Mat& y) -> Mat {
  auto out = Mat{};
  for (auto i = 0; i != 4; ++i)
    for (auto j = 0; j != 4; ++j)
      for (auto k = 0; k != 4; ++k) out[i][j] += x[i][k] * y[k][j];
  return out;
}

// exp(m) by scaling and squaring of a 30-term Taylor series in long double; shares no code with Delphy.
auto mat_exp(const Mat& m) -> Mat {
  auto norm = 0.0L;
  for (const auto& row : m) for (auto v : row) norm = std::max(norm, std::fabs(v));
  auto squarings = 0;
  while (norm > 0.1L) { norm /= 2; ++squarings; }
  auto scaled = m;
  for (auto& row : scaled) for (auto& v : row) v /= std::pow(2.0L, squarings);
  auto term = Mat{};
  auto sum = Mat{};
  for (auto i = 0; i != 4; ++i) { term[i][i] = 1.0L; sum[i][i] = 1.0L; }
  for (auto n = 1; n != 31; ++n) {
    term = mat_mul(term, scaled);
    for (auto i = 0; i != 4; ++i)
      for (auto j = 0; j != 4; ++j) { term[i][j] /= n; sum[i][j] += term[i][j]; }
  }
  for (auto s = 0; s != squarings; ++s) sum = mat_mul(sum, sum);
  return sum;
}

auto transition_matrix(const Site_evo_model& evo, double t) -> Mat {
  auto m = Mat{};
  for (auto a : k_all_real_seq_letters)
    for (auto b : k_all_real_seq_letters) m[index_of(a)][index_of(b)] = evo.q_ab[a][b] * evo.mu * t;
  return mat_exp(m);
}

auto make_model(std::string_view code, std::vector<double> rates, std::array<double, 4> pi,
                double mu = 1.0) -> Subst_model {
  auto model = Subst_model{};
  model.mu = mu;
  model.grouping = Exchangeability_grouping::from_code(code);
  model.class_rate = std::move(rates);
  model.frequency_mode = Frequency_mode::estimated;
  model.pi_a[A] = pi[0];
  model.pi_a[C] = pi[1];
  model.pi_a[G] = pi[2];
  model.pi_a[T] = pi[3];
  return model;
}

// Random positive rates with the reference class held at one, and random frequencies.
auto random_model(const Exchangeability_grouping& grouping, std::mt19937& engine) -> Subst_model {
  auto model = Subst_model{};
  model.mu = 1.0;
  model.grouping = grouping;
  model.frequency_mode = Frequency_mode::estimated;
  auto rate = std::uniform_real_distribution<double>{0.1, 6.0};
  model.class_rate.assign(grouping.num_classes(), 1.0);
  for (auto k = 0; k != grouping.num_classes(); ++k) {
    if (k != grouping.reference_class()) { model.class_rate[k] = rate(engine); }
  }
  auto weight = std::uniform_real_distribution<double>{0.5, 2.0};
  auto total = 0.0;
  for (auto a : k_all_real_seq_letters) { model.pi_a[a] = weight(engine); total += model.pi_a[a]; }
  for (auto a : k_all_real_seq_letters) { model.pi_a[a] /= total; }
  return model;
}

}  // namespace

TEST(Exchangeability_grouping_test, there_are_exactly_203_canonical_groupings) {
  auto all = all_exchangeability_groupings();
  EXPECT_EQ(std::ssize(all), 203);  // Bell(6)

  auto codes = std::set<std::string>{};
  for (const auto& g : all) {
    codes.insert(g.code());
    // Canonical form: a restricted growth string.
    auto high = -1;
    for (auto i = 0; i != k_num_exchangeabilities; ++i) {
      EXPECT_LE(g.class_of(i), high + 1) << g.code();
      high = std::max(high, g.class_of(i));
    }
    EXPECT_EQ(g.num_classes(), high + 1) << g.code();
    EXPECT_EQ(g.num_free_rates(), g.num_classes() - 1) << g.code();
  }
  EXPECT_EQ(std::ssize(codes), 203) << "the groupings must be pairwise distinct";
}

TEST(Exchangeability_grouping_test, every_grouping_of_six_elements_canonicalizes_into_the_table) {
  // All 10^6 strings over the digits 0-8 of length six would be slow; the 46656 strings over six
  // digits already cover every partition of the six exchangeabilities.
  auto codes = std::set<std::string>{};
  auto digits = std::array<char, k_num_exchangeabilities>{};
  auto recurse = [&](auto&& self, int index) -> void {
    if (index == k_num_exchangeabilities) {
      codes.insert(Exchangeability_grouping::from_code(
          std::string_view{digits.data(), digits.size()}).code());
      return;
    }
    for (auto d = '0'; d <= '5'; ++d) { digits[index] = d; self(self, index + 1); }
  };
  recurse(recurse, 0);
  EXPECT_EQ(std::ssize(codes), 203);

  auto table = std::set<std::string>{};
  for (const auto& g : all_exchangeability_groupings()) { table.insert(g.code()); }
  EXPECT_EQ(codes, table);
}

TEST(Exchangeability_grouping_test, codes_that_differ_only_in_the_digit_names_are_the_same_grouping) {
  EXPECT_EQ(Exchangeability_grouping::from_code("101101").code(), "010010");
  EXPECT_EQ(Exchangeability_grouping::from_code("010010").code(), "010010");
  EXPECT_EQ(Exchangeability_grouping::from_code("989898").code(), "010101");
  EXPECT_EQ(Exchangeability_grouping::from_code("543210").code(), "012345");
  EXPECT_EQ(Exchangeability_grouping::from_code("111111").code(), "000000");
  EXPECT_TRUE(Exchangeability_grouping::from_code("101101") ==
              Exchangeability_grouping::from_code("010010"));
}

TEST(Exchangeability_grouping_test, invalid_codes_are_refused_with_an_explanation) {
  EXPECT_THROW(Exchangeability_grouping::from_code("01001"), std::invalid_argument);
  EXPECT_THROW(Exchangeability_grouping::from_code("0100100"), std::invalid_argument);
  EXPECT_THROW(Exchangeability_grouping::from_code(""), std::invalid_argument);
  EXPECT_THROW(Exchangeability_grouping::from_code("01x010"), std::invalid_argument);
  EXPECT_THROW(Exchangeability_grouping::from_code("01-010"), std::invalid_argument);
  try {
    Exchangeability_grouping::from_code("0100");
    FAIL() << "expected a refusal";
  } catch (const std::invalid_argument& e) {
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("exactly 6 digits"));
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("AC, AG, AT, CG, CT, GT"));
  }
}

TEST(Exchangeability_grouping_test, the_reference_class_is_the_class_of_G_T) {
  EXPECT_EQ(exchangeability_name(k_reference_exchangeability), "GT");
  for (const auto& g : all_exchangeability_groupings()) {
    EXPECT_EQ(g.reference_class(), g.class_of(5)) << g.code();
  }
  EXPECT_EQ(Exchangeability_grouping::from_code("012345").reference_class(), 5);
  EXPECT_EQ(Exchangeability_grouping::from_code("010010").reference_class(), 0);
  EXPECT_EQ(Exchangeability_grouping::from_code("000000").reference_class(), 0);
}

TEST(Subst_model_test, every_grouping_gives_a_valid_reversible_normalized_rate_matrix) {
  auto engine = std::mt19937{20260101};
  for (const auto& grouping : all_exchangeability_groupings()) {
    for (auto repeat = 0; repeat != 3; ++repeat) {
      auto model = random_model(grouping, engine);
      ASSERT_NO_THROW(model.validate()) << grouping.code();
      auto evo = model.derive_site_evo_model();

      for (auto a : k_all_real_seq_letters) {
        auto row = 0.0;
        for (auto b : k_all_real_seq_letters) {
          if (a != b) {
            EXPECT_GT(evo.q_ab[a][b], 0.0) << grouping.code() << " " << a << b;
          }
          row += evo.q_ab[a][b];
        }
        EXPECT_NEAR(row, 0.0, 1e-12) << "row sum " << grouping.code();
        EXPECT_LT(evo.q_ab[a][a], 0.0) << grouping.code();
      }

      // Detailed balance: pi_a Q_ab == pi_b Q_ba.
      for (auto a : k_all_real_seq_letters) {
        for (auto b : k_all_real_seq_letters) {
          EXPECT_NEAR(model.pi_a[a] * evo.q_ab[a][b], model.pi_a[b] * evo.q_ab[b][a], 1e-13)
              << grouping.code() << " " << a << b;
        }
      }

      // Stationarity: pi^T Q == 0.
      for (auto b : k_all_real_seq_letters) {
        auto column = 0.0;
        for (auto a : k_all_real_seq_letters) { column += model.pi_a[a] * evo.q_ab[a][b]; }
        EXPECT_NEAR(column, 0.0, 1e-13) << grouping.code();
      }

      // Mean substitution rate one: -sum_a pi_a Q_aa == 1.
      auto mean_rate = 0.0;
      for (auto a : k_all_real_seq_letters) { mean_rate -= model.pi_a[a] * evo.q_ab[a][a]; }
      EXPECT_NEAR(mean_rate, 1.0, 1e-13) << grouping.code();
    }
  }
}

TEST(Subst_model_test, the_exchangeabilities_of_a_class_are_equal_and_G_T_is_one) {
  auto engine = std::mt19937{777};
  for (const auto& grouping : all_exchangeability_groupings()) {
    auto model = random_model(grouping, engine);
    EXPECT_EQ(model.exchangeability(k_reference_exchangeability), 1.0) << grouping.code();
    for (auto i = 0; i != k_num_exchangeabilities; ++i) {
      for (auto j = 0; j != k_num_exchangeabilities; ++j) {
        if (grouping.class_of(i) == grouping.class_of(j)) {
          EXPECT_EQ(model.exchangeability(i), model.exchangeability(j)) << grouping.code();
        }
      }
    }
    // Q_ab / (s_ab pi_b) is the same constant for every off-diagonal entry.
    auto evo = model.derive_site_evo_model();
    auto scale = 0.0;
    for (auto i = 0; i != k_num_exchangeabilities; ++i) {
      auto [a, b] = exchangeability_pairs()[i];
      auto here = evo.q_ab[a][b] / (model.exchangeability(i) * model.pi_a[b]);
      if (scale == 0.0) { scale = here; }
      EXPECT_NEAR(here, scale, 1e-12 * scale) << grouping.code();
      auto back = evo.q_ab[b][a] / (model.exchangeability(i) * model.pi_a[a]);
      EXPECT_NEAR(back, scale, 1e-12 * scale) << grouping.code();
    }
  }
}

TEST(Subst_model_test, HKY85_reproduces_the_historical_HKY_matrix_bit_for_bit) {
  for (auto kappa : {0.5, 1.0, 2.0, 3.7, 10.0}) {
    for (auto pi : std::vector<std::array<double, 4>>{
             {0.25, 0.25, 0.25, 0.25}, {0.3, 0.2, 0.2, 0.3}, {0.1, 0.4, 0.35, 0.15}}) {
      auto hky = Hky_model{};
      hky.mu = 1.5e-5;
      hky.kappa = kappa;
      hky.pi_a[A] = pi[0]; hky.pi_a[C] = pi[1]; hky.pi_a[G] = pi[2]; hky.pi_a[T] = pi[3];

      // 010010: class 0 holds the four transversions (and G-T, the reference), class 1 the transitions.
      auto generic = make_model("010010", {1.0, kappa}, pi, hky.mu);
      auto a_evo = hky.derive_site_evo_model();
      auto b_evo = generic.derive_site_evo_model();
      EXPECT_EQ(a_evo.mu, b_evo.mu);
      for (auto x : k_all_real_seq_letters) {
        EXPECT_EQ(a_evo.pi_a[x], b_evo.pi_a[x]);
        for (auto y : k_all_real_seq_letters) {
          EXPECT_EQ(a_evo.q_ab[x][y], b_evo.q_ab[x][y])
              << "kappa " << kappa << " " << x << y;  // bit-for-bit, not just close
        }
      }
    }
  }
}

TEST(Subst_model_test, nested_models_agree_exactly_under_the_nesting_constraint) {
  auto equal = std::array<double, 4>{0.25, 0.25, 0.25, 0.25};
  auto uneven = std::array<double, 4>{0.3, 0.2, 0.2, 0.3};

  // JC69 == HKY85 with kappa 1 and equal frequencies == GTR with all rates 1 and equal frequencies.
  auto jc = make_model("000000", {1.0}, equal);
  auto hky_as_jc = make_model("010010", {1.0, 1.0}, equal);
  auto gtr_as_jc = make_model("012345", {1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, equal);
  auto jc_evo = jc.derive_site_evo_model();
  for (const auto& other : {hky_as_jc, gtr_as_jc}) {
    auto evo = other.derive_site_evo_model();
    for (auto a : k_all_real_seq_letters)
      for (auto b : k_all_real_seq_letters) EXPECT_NEAR(jc_evo.q_ab[a][b], evo.q_ab[a][b], 1e-15);
  }
  // JC69's off-diagonal rate is 1/3.
  EXPECT_NEAR(jc_evo.q_ab[A][C], 1.0 / 3.0, 1e-15);

  // HKY85 == TN93 with the two transition rates equal == GTR with the HKY constraint.
  auto kappa = 3.25;
  auto hky = make_model("010010", {1.0, kappa}, uneven);
  auto tn93_as_hky = make_model("010020", {1.0, kappa, kappa}, uneven);
  auto gtr_as_hky = make_model("012345", {1.0, kappa, 1.0, 1.0, kappa, 1.0}, uneven);
  auto hky_evo = hky.derive_site_evo_model();
  for (const auto& other : {tn93_as_hky, gtr_as_hky}) {
    auto evo = other.derive_site_evo_model();
    for (auto a : k_all_real_seq_letters)
      for (auto b : k_all_real_seq_letters) EXPECT_NEAR(hky_evo.q_ab[a][b], evo.q_ab[a][b], 1e-15);
  }

  // TN93 with distinct transition rates == GTR under the same constraint.
  auto tn93 = make_model("010020", {1.0, 2.5, 4.5}, uneven);
  auto gtr_as_tn93 = make_model("012345", {1.0, 2.5, 1.0, 1.0, 4.5, 1.0}, uneven);
  auto tn_evo = tn93.derive_site_evo_model();
  auto gtr_evo = gtr_as_tn93.derive_site_evo_model();
  for (auto a : k_all_real_seq_letters)
    for (auto b : k_all_real_seq_letters) EXPECT_NEAR(tn_evo.q_ab[a][b], gtr_evo.q_ab[a][b], 1e-15);
}

TEST(Subst_model_test, every_grouping_is_a_constrained_GTR) {
  // A model is the GTR whose six exchangeabilities repeat the class rates; the matrices must agree.
  auto engine = std::mt19937{4242};
  for (const auto& grouping : all_exchangeability_groupings()) {
    auto model = random_model(grouping, engine);
    auto gtr = model;
    gtr.grouping = Exchangeability_grouping::from_code("012345");
    gtr.class_rate.assign(k_num_exchangeabilities, 1.0);
    for (auto i = 0; i != k_num_exchangeabilities; ++i) {
      gtr.class_rate[i] = model.exchangeability(i);
    }
    // Rescaling all six exchangeabilities by the reference rate leaves Q unchanged, which is how the
    // GTR form holds G-T at one.
    auto reference = gtr.class_rate[k_reference_exchangeability];
    for (auto& r : gtr.class_rate) { r /= reference; }
    ASSERT_NO_THROW(gtr.validate()) << grouping.code();
    auto a_evo = model.derive_site_evo_model();
    auto b_evo = gtr.derive_site_evo_model();
    for (auto a : k_all_real_seq_letters)
      for (auto b : k_all_real_seq_letters)
        EXPECT_NEAR(a_evo.q_ab[a][b], b_evo.q_ab[a][b], 1e-13) << grouping.code();
  }
}

TEST(Subst_model_test, scaling_every_exchangeability_leaves_the_normalized_matrix_unchanged) {
  auto engine = std::mt19937{99};
  for (const auto& grouping : all_exchangeability_groupings()) {
    auto model = random_model(grouping, engine);
    auto scaled = model;
    for (auto& r : scaled.class_rate) { r *= 7.5; }
    auto a_evo = model.derive_site_evo_model();
    auto b_evo = scaled.derive_site_evo_model();
    for (auto a : k_all_real_seq_letters)
      for (auto b : k_all_real_seq_letters)
        EXPECT_NEAR(a_evo.q_ab[a][b], b_evo.q_ab[a][b], 1e-13) << grouping.code();
  }
}

TEST(Subst_model_test, transition_probabilities_are_stochastic_and_approach_the_stationary_vector) {
  auto engine = std::mt19937{31337};
  for (const auto& grouping : all_exchangeability_groupings()) {
    auto model = random_model(grouping, engine);
    auto evo = model.derive_site_evo_model();
    for (auto t : {1e-6, 0.01, 0.5, 2.0}) {
      auto p = transition_matrix(evo, t);
      for (auto a = 0; a != 4; ++a) {
        auto row = 0.0L;
        for (auto b = 0; b != 4; ++b) {
          EXPECT_GE(p[a][b], 0.0L) << grouping.code();
          EXPECT_LE(p[a][b], 1.0L) << grouping.code();
          row += p[a][b];
        }
        EXPECT_NEAR(static_cast<double>(row), 1.0, 1e-12) << grouping.code();
      }
      // Reversibility of the transition matrix: pi_a P_ab == pi_b P_ba.
      for (auto a : k_all_real_seq_letters) {
        for (auto b : k_all_real_seq_letters) {
          EXPECT_NEAR(model.pi_a[a] * static_cast<double>(p[index_of(a)][index_of(b)]),
                      model.pi_a[b] * static_cast<double>(p[index_of(b)][index_of(a)]), 1e-12)
              << grouping.code();
        }
      }
    }
    // Long time: every row tends to pi.
    auto far = transition_matrix(evo, 2000.0);
    for (auto a : k_all_real_seq_letters) {
      for (auto b : k_all_real_seq_letters) {
        EXPECT_NEAR(static_cast<double>(far[index_of(a)][index_of(b)]), model.pi_a[b], 1e-6)
            << grouping.code();
      }
    }
  }
}

TEST(Subst_model_test, the_expected_number_of_substitutions_over_time_t_is_mu_t) {
  // -sum_a pi_a Q_aa == 1 means the expected number of events per site over t is mu t; checked here
  // against the derivative of the transition matrix at zero.
  auto engine = std::mt19937{5};
  for (const auto& grouping : all_exchangeability_groupings()) {
    auto model = random_model(grouping, engine);
    model.mu = 0.037;
    auto evo = model.derive_site_evo_model();
    auto expected = 0.0;
    for (auto a : k_all_real_seq_letters) { expected += model.pi_a[a] * evo.mu * evo.q_a(a); }
    EXPECT_NEAR(expected, model.mu, 1e-14) << grouping.code();
  }
}

TEST(Subst_model_test, invalid_parameters_are_refused_with_an_explanation) {
  auto base = make_model("012345", {1.0, 2.0, 3.0, 4.0, 5.0, 1.0}, {0.25, 0.25, 0.25, 0.25});
  EXPECT_NO_THROW(base.validate());

  auto wrong_count = base;
  wrong_count.class_rate = {1.0, 2.0};
  EXPECT_THROW(wrong_count.validate(), std::invalid_argument);

  auto negative = base;
  negative.class_rate[1] = -1.0;
  EXPECT_THROW(negative.validate(), std::invalid_argument);

  auto zero = base;
  zero.class_rate[1] = 0.0;
  EXPECT_THROW(zero.validate(), std::invalid_argument);

  auto unpinned = base;
  unpinned.class_rate[k_reference_exchangeability] = 2.0;
  EXPECT_THROW(unpinned.validate(), std::invalid_argument);

  auto bad_freqs = base;
  bad_freqs.pi_a[A] = 0.0;
  EXPECT_THROW(bad_freqs.validate(), std::invalid_argument);

  auto unnormalized = base;
  unnormalized.pi_a[A] = 0.3;
  EXPECT_THROW(unnormalized.validate(), std::invalid_argument);

  auto bad_mu = base;
  bad_mu.mu = -1.0;
  EXPECT_THROW(bad_mu.validate(), std::invalid_argument);
}

// Builds a model with the given frequencies, JC exchangeabilities and mu = 1.
auto model_with_frequencies(std::array<double, 4> pi) -> Subst_model {
  return make_model("000000", {1.0}, pi);
}

// The largest off-diagonal rate of `model`, and its mean substitution rate.
auto worst_rate_and_mean(const Subst_model& model) -> std::pair<double, double> {
  auto evo = model.derive_site_evo_model();
  auto worst = 0.0;
  auto mean = 0.0;
  for (auto a : k_all_real_seq_letters) {
    for (auto b : k_all_real_seq_letters) {
      if (a != b) { worst = std::max(worst, evo.q_ab[a][b]); }
    }
    mean -= model.pi_a[a] * evo.q_ab[a][a];
  }
  return {worst, mean};
}

TEST(Subst_model_test, frequencies_too_extreme_for_the_normalization_are_refused) {
  // Each frequency lies strictly between 0 and 1 and they sum to 1 to within the tolerance, yet the
  // scale factor pi^T r pi shrinks until dividing by it overflows, and every rate out of the rare
  // states comes out infinite.
  auto overflowing = model_with_frequencies({1.0 - 1e-10, 1e-320, 1e-320, 1e-320});
  auto [worst, mean] = worst_rate_and_mean(overflowing);
  EXPECT_FALSE(std::isfinite(worst));
  EXPECT_FALSE(std::isfinite(mean));
  try {
    overflowing.validate();
    FAIL() << "expected a refusal";
  } catch (const std::invalid_argument& e) {
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("too extreme for the mean rate "
                                                          "normalization"));
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("The smallest frequency is"));
  }

  // The first step past the representable range in this family.
  EXPECT_THROW(model_with_frequencies({1.0 - 1e-10, 5e-310, 5e-310, 5e-310}).validate(),
               std::invalid_argument);
}

TEST(Subst_model_test, extreme_but_representable_frequencies_are_still_accepted) {
  // The bound is the representability of the matrix and nothing tighter: a rate of 1.7e299 is
  // extreme but perfectly finite, and the mean rate still comes out at one.
  auto skewed = model_with_frequencies({1.0 - 1e-10, 1e-300, 1e-300, 1e-300});
  EXPECT_NO_THROW(skewed.validate());
  auto [worst, mean] = worst_rate_and_mean(skewed);
  EXPECT_TRUE(std::isfinite(worst));
  EXPECT_NEAR(worst / 1.6666666666666666e+299, 1.0, 1e-9);
  EXPECT_NEAR(mean, 1.0, 1e-15);

  // The last step inside the representable range in this family: 1.7e308 against a largest double
  // of 1.8e308.
  auto edge = model_with_frequencies({1.0 - 1e-10, 1e-309, 1e-309, 1e-309});
  EXPECT_NO_THROW(edge.validate());
  EXPECT_TRUE(std::isfinite(worst_rate_and_mean(edge).first));

  // A lower bound on each frequency would have to reject these, but there is nothing wrong with
  // them: two frequencies near one half keep the scale factor at ~0.5 whatever the other two do.
  auto two_large = model_with_frequencies({0.5, 0.5 - 2e-320, 1e-320, 1e-320});
  EXPECT_NO_THROW(two_large.validate());
  auto [two_large_worst, two_large_mean] = worst_rate_and_mean(two_large);
  EXPECT_TRUE(std::isfinite(two_large_worst));
  EXPECT_NEAR(two_large_mean, 1.0, 1e-15);
}

// The family {eps, big, eps, eps, eps, 1} with uniform frequencies: the scale factor is
// c = (big + 1 + 4 eps) / 8 and the smallest normalized entry is 2 eps / (big + 1 + 4 eps), so the
// ratio big/eps is what decides whether that entry is representable, not the size of either rate.
auto model_with_exchangeability_ratio(double eps, double big) -> Subst_model {
  return make_model("012345", {eps, big, eps, eps, eps, 1.0}, {0.25, 0.25, 0.25, 0.25});
}

TEST(Subst_model_test, exchangeabilities_too_extreme_for_the_normalization_are_refused) {
  // Grouping 012345 with uniform frequencies and these class rates passes every per-parameter check,
  // and the mean substitution rate still comes out at exactly one, because the normalization makes it
  // one however the rate is distributed among the entries: here the single A-G pair carries all of
  // it.  What the normalization does to the rest is round it away.  The scale factor is
  // c = pi^T r pi = 1.25e299, so s_GT = 1 gives 2e-300 and survives, while the five
  // exchangeabilities of 1e-100 give 2e-401 and underflow to exactly zero.
  auto underflowing = make_model("012345", {1e-100, 1e300, 1e-100, 1e-100, 1e-100, 1.0},
                                 {0.25, 0.25, 0.25, 0.25});
  auto evo = underflowing.derive_site_evo_model();

  // Eight of the twelve off-diagonals are zero, so C is both absorbing and unreachable and A is cut
  // off from T; what is left is {A, G} exchanging at rate 2 with T hanging off G at 2e-300.
  auto zeros = std::vector<std::string>{};
  for (auto a : k_all_real_seq_letters) {
    for (auto b : k_all_real_seq_letters) {
      if (a == b) { continue; }
      EXPECT_TRUE(std::isfinite(evo.q_ab[a][b])) << a << b;
      if (evo.q_ab[a][b] == 0.0) { zeros.push_back(std::string{} + to_char(a) + to_char(b)); }
    }
  }
  EXPECT_THAT(zeros, testing::ElementsAre("AC", "AT", "CA", "CG", "CT", "GC", "TA", "TC"));

  // Neither of the other two guarantees of validate() is violated, which is why this needs a check of
  // its own: every rate is finite, and the mean rate is one to the last bit rather than to 1e-9.
  auto [worst, mean] = worst_rate_and_mean(underflowing);
  EXPECT_TRUE(std::isfinite(worst));
  EXPECT_EQ(mean, 1.0);

  // The consequence: the transition probabilities out of C stay at (0, 1, 0, 0) however long the
  // branch, instead of approaching the stationary vector this model declares.
  for (auto t : {1.0, 1e6, 1e12}) {
    auto p = transition_matrix(evo, t);
    EXPECT_NEAR(static_cast<double>(p[index_of(C)][index_of(C)]), 1.0, 1e-12) << t;
    EXPECT_NEAR(static_cast<double>(p[index_of(C)][index_of(C)]) - underflowing.pi_a[C], 0.75, 1e-12)
        << t;
  }

  try {
    underflowing.validate();
    FAIL() << "expected a refusal";
  } catch (const std::invalid_argument& e) {
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("works out to 0"));
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("not a finite positive number"));
    EXPECT_THAT(std::string{e.what()},
                testing::HasSubstr("too extreme for the mean rate normalization"));
    EXPECT_THAT(std::string{e.what()},
                testing::HasSubstr("only the ratios of the exchangeabilities matter"));
  }

  // The boundary, measured on the family above: a ratio of 1e323 between the largest and the smallest
  // exchangeability still gives a representable rate of 2e-323, and 1e324 does not.
  EXPECT_NO_THROW(model_with_exchangeability_ratio(1e-100, 1e223).validate());
  EXPECT_THROW(model_with_exchangeability_ratio(1e-100, 1e224).validate(), std::invalid_argument);

  // The same two ratios with both exchangeabilities moved a hundred decades down: the boundary
  // travels with the ratio, which is why a bound on either rate on its own would be the wrong check.
  EXPECT_NO_THROW(model_with_exchangeability_ratio(1e-200, 1e123).validate());
  EXPECT_THROW(model_with_exchangeability_ratio(1e-200, 1e124).validate(), std::invalid_argument);
}

TEST(Subst_model_test, frequencies_can_tip_otherwise_usable_exchangeabilities_into_the_underflow) {
  // An underflow driven by the frequencies alone does not exist.  With every exchangeability equal
  // the scale factor is c = 2 sum_{a<b} pi_a pi_b, which is largest at the uniform vector, where it
  // is 3/4; so q_ab = pi_b / c >= (4/3) pi_b, and every pi_b that passes the support check is a
  // positive double.  Extreme frequencies therefore overflow, which the finite half of the check has
  // always caught, and never underflow.
  for (auto d : {1e-5, 1e-10, 1e-15}) {
    auto rare = model_with_frequencies({1.0 - 3.0 * d, d, d, d});
    EXPECT_NO_THROW(rare.validate()) << d;
    auto evo = rare.derive_site_evo_model();
    for (auto a : k_all_real_seq_letters) {
      for (auto b : k_all_real_seq_letters) {
        if (a != b) { EXPECT_GT(evo.q_ab[a][b], 0.0) << d << " " << a << b; }
      }
    }
  }

  // What the frequencies can do is tip exchangeabilities that are usable on their own.  With
  // s_AG = 1e300 and every other exchangeability at one, the ratio is 1e300 and uniform frequencies
  // give an ordinary matrix whose smallest entry is 2e-300.
  auto wide = make_model("012345", {1.0, 1e300, 1.0, 1.0, 1.0, 1.0}, {0.25, 0.25, 0.25, 0.25});
  EXPECT_NO_THROW(wide.validate());
  EXPECT_NEAR(wide.derive_site_evo_model().q_ab[G][T] / 2e-300, 1.0, 1e-9);

  // Holding A and G near one half keeps c at 5e299 while shrinking the numerator pi_b, and the rates
  // into the rare states reach zero even though the exchangeabilities have not changed.
  auto tipped = make_model("012345", {1.0, 1e300, 1.0, 1.0, 1.0, 1.0}, {0.5, 1e-24, 0.5, 1e-24});
  EXPECT_EQ(tipped.derive_site_evo_model().q_ab[A][C], 0.0);
  EXPECT_THROW(tipped.validate(), std::invalid_argument);
}

TEST(Subst_model_test, subnormal_but_nonzero_rates_are_still_accepted) {
  // The refusal is of rates that are not strictly positive, not of rates that are not normal: two
  // frequencies near one half keep the scale factor at about 0.5 whatever the other two do, and the
  // rates into the rare states come out as subnormal doubles rather than as zero.  Those models are
  // usable and must stay accepted.
  auto two_large = model_with_frequencies({0.5, 0.5 - 2e-320, 1e-320, 1e-320});
  EXPECT_NO_THROW(two_large.validate());
  auto evo = two_large.derive_site_evo_model();
  auto smallest = std::numeric_limits<double>::infinity();
  for (auto a : k_all_real_seq_letters) {
    for (auto b : k_all_real_seq_letters) {
      if (a != b) {
        EXPECT_GT(evo.q_ab[a][b], 0.0) << a << b;
        smallest = std::min(smallest, evo.q_ab[a][b]);
      }
    }
  }
  EXPECT_LT(smallest, std::numeric_limits<double>::min());  // subnormal, and still accepted
  EXPECT_GT(smallest, 0.0);

  // The last ratio of exchangeabilities whose smallest rate is the smallest subnormal double of all.
  auto edge = model_with_exchangeability_ratio(1e-100, 6e223);
  EXPECT_NO_THROW(edge.validate());
  auto edge_evo = edge.derive_site_evo_model();
  EXPECT_EQ(edge_evo.q_ab[A][C], std::numeric_limits<double>::denorm_min());
}

TEST(Subst_model_test, a_non_zero_exchangeability_diagonal_is_refused) {
  auto r_ab = Seq_matrix<double>{0.0};
  for (auto i = 0; i != k_num_exchangeabilities; ++i) {
    auto [a, b] = exchangeability_pairs()[i];
    r_ab[a][b] = 1.0;
    r_ab[b][a] = 1.0;
  }
  auto pi_a = Seq_vector<double>{1.0 / k_num_real_seq_letters};
  EXPECT_NO_THROW(derive_site_evo_model_from_exchangeabilities(1.0, r_ab, pi_a));

  // Left unchecked, this normalizes against a scale factor that counts a substitution of A for
  // itself, and the mean substitution rate silently comes out at 0.70588 instead of 1.
  r_ab[A][A] = 5.0;
  try {
    derive_site_evo_model_from_exchangeabilities(1.0, r_ab, pi_a);
    FAIL() << "expected a refusal";
  } catch (const std::invalid_argument& e) {
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("exchangeability of A with itself is 5"));
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("must be zero"));
  }
}

TEST(Subst_model_test, the_alias_table_matches_the_published_codes_and_degrees_of_freedom) {
  struct Expected { std::string_view name; std::string_view code; Frequency_mode freqs; int df; };
  // IQ-TREE's DNA model table: the code and the number of free parameters (exchangeabilities plus
  // frequencies).
  const auto table = std::vector<Expected>{
      {"JC",    "000000", Frequency_mode::equal,     0},
      {"JC69",  "000000", Frequency_mode::equal,     0},
      {"F81",   "000000", Frequency_mode::estimated, 3},
      {"K80",   "010010", Frequency_mode::equal,     1},
      {"K2P",   "010010", Frequency_mode::equal,     1},
      {"HKY",   "010010", Frequency_mode::estimated, 4},
      {"HKY85", "010010", Frequency_mode::estimated, 4},
      {"TN",    "010020", Frequency_mode::estimated, 5},
      {"TN93",  "010020", Frequency_mode::estimated, 5},
      {"TNe",   "010020", Frequency_mode::equal,     2},
      {"K81",   "012210", Frequency_mode::equal,     2},
      {"K3P",   "012210", Frequency_mode::equal,     2},
      {"K81u",  "012210", Frequency_mode::estimated, 5},
      {"TPM2",  "010212", Frequency_mode::equal,     2},
      {"TPM2u", "010212", Frequency_mode::estimated, 5},
      {"TPM3",  "012012", Frequency_mode::equal,     2},
      {"TPM3u", "012012", Frequency_mode::estimated, 5},
      {"TIM",   "012230", Frequency_mode::estimated, 6},
      {"TIMe",  "012230", Frequency_mode::equal,     3},
      {"TIM2",  "010232", Frequency_mode::estimated, 6},
      {"TIM2e", "010232", Frequency_mode::equal,     3},
      {"TIM3",  "012032", Frequency_mode::estimated, 6},
      {"TIM3e", "012032", Frequency_mode::equal,     3},
      {"TVM",   "012314", Frequency_mode::estimated, 7},
      {"TVMe",  "012314", Frequency_mode::equal,     4},
      {"SYM",   "012345", Frequency_mode::equal,     5},
      {"GTR",   "012345", Frequency_mode::estimated, 8}};

  for (const auto& expected : table) {
    const auto* alias = find_subst_model_alias(expected.name);
    ASSERT_NE(alias, nullptr) << expected.name;
    EXPECT_EQ(alias->frequencies, expected.freqs) << expected.name;
    auto grouping = Exchangeability_grouping::from_code(alias->code);
    EXPECT_EQ(grouping.code(), expected.code) << expected.name;
    auto free_frequencies = expected.freqs == Frequency_mode::estimated ? 3 : 0;
    EXPECT_EQ(grouping.num_free_rates() + free_frequencies, expected.df) << expected.name;
  }
  EXPECT_EQ(std::ssize(subst_model_aliases()), std::ssize(table));
  EXPECT_EQ(find_subst_model_alias("hky85"), find_subst_model_alias("HKY85"));
  EXPECT_EQ(find_subst_model_alias("not-a-model"), nullptr);
}

TEST(Subst_model_test, model_specifications_are_parsed_and_bad_ones_refused) {
  auto hky = parse_subst_model("HKY85");
  EXPECT_EQ(hky.grouping.code(), "010010");
  EXPECT_EQ(hky.frequency_mode, Frequency_mode::estimated);
  EXPECT_EQ(std::ssize(hky.class_rate), 2);
  EXPECT_EQ(hky.class_rate[0], 1.0);
  EXPECT_EQ(hky.class_rate[1], 1.0);

  EXPECT_EQ(parse_subst_model("JC69").grouping.code(), "000000");
  EXPECT_EQ(parse_subst_model("JC69").frequency_mode, Frequency_mode::equal);
  EXPECT_EQ(parse_subst_model("GTR").grouping.code(), "012345");
  EXPECT_EQ(parse_subst_model("SYM").frequency_mode, Frequency_mode::equal);

  // A bare code defaults to estimated frequencies; the suffixes override it.
  EXPECT_EQ(parse_subst_model("010020").grouping.code(), "010020");
  EXPECT_EQ(parse_subst_model("010020").frequency_mode, Frequency_mode::estimated);
  EXPECT_EQ(parse_subst_model("101101").grouping.code(), "010010");
  EXPECT_EQ(parse_subst_model("HKY85+FQ").frequency_mode, Frequency_mode::equal);
  EXPECT_EQ(parse_subst_model("JC69+FO").frequency_mode, Frequency_mode::estimated);
  EXPECT_EQ(parse_subst_model("012345+fq").frequency_mode, Frequency_mode::equal);
  for (auto a : k_all_real_seq_letters) { EXPECT_EQ(parse_subst_model("GTR+FQ").pi_a[a], 0.25); }

  EXPECT_THROW(parse_subst_model(""), std::invalid_argument);
  EXPECT_THROW(parse_subst_model("NOSUCH"), std::invalid_argument);
  EXPECT_THROW(parse_subst_model("01001"), std::invalid_argument);
  EXPECT_THROW(parse_subst_model("HKY85+G4"), std::invalid_argument);
  EXPECT_THROW(parse_subst_model("HKY85+I"), std::invalid_argument);
  EXPECT_THROW(parse_subst_model("UNREST"), std::invalid_argument);
}

TEST(Subst_model_test, a_grouping_can_be_named_back) {
  auto hky = Exchangeability_grouping::from_code("010010");
  EXPECT_THAT(subst_model_names_of(hky, Frequency_mode::estimated),
              testing::UnorderedElementsAre("HKY", "HKY85"));
  EXPECT_THAT(subst_model_names_of(hky, Frequency_mode::equal),
              testing::UnorderedElementsAre("K80", "K2P"));
  EXPECT_THAT(subst_model_names_of(Exchangeability_grouping::from_code("012345"),
                                   Frequency_mode::equal),
              testing::ElementsAre("SYM"));
  // Most of the 203 groupings have no published name, which is not an error.
  EXPECT_TRUE(subst_model_names_of(Exchangeability_grouping::from_code("001122"),
                                   Frequency_mode::estimated).empty());
}

TEST(Subst_model_test, frequency_modes_round_trip_through_their_names) {
  for (auto mode : {Frequency_mode::equal, Frequency_mode::fixed, Frequency_mode::estimated}) {
    EXPECT_EQ(frequency_mode_from_string(to_string(mode)), mode);
  }
  EXPECT_EQ(frequency_mode_from_string("ESTIMATED"), Frequency_mode::estimated);
  EXPECT_THROW(frequency_mode_from_string(""), std::invalid_argument);
  EXPECT_THROW(frequency_mode_from_string("free"), std::invalid_argument);
}

TEST(Subst_model_test, out_of_range_exchangeability_indices_are_refused) {
  EXPECT_EQ(exchangeability_name(0), "AC");
  EXPECT_EQ(exchangeability_name(1), "AG");
  EXPECT_EQ(exchangeability_name(2), "AT");
  EXPECT_EQ(exchangeability_name(3), "CG");
  EXPECT_EQ(exchangeability_name(4), "CT");
  EXPECT_EQ(exchangeability_name(5), "GT");
  EXPECT_THROW(exchangeability_name(-1), std::invalid_argument);
  EXPECT_THROW(exchangeability_name(k_num_exchangeabilities), std::invalid_argument);

  auto gtr = Exchangeability_grouping::from_code("012345");
  EXPECT_THROW(gtr.class_of(-1), std::invalid_argument);
  EXPECT_THROW(gtr.class_of(k_num_exchangeabilities), std::invalid_argument);

  // The pairs are in the same order as the names, and each letter pair appears exactly once.
  auto pairs = exchangeability_pairs();
  ASSERT_EQ(std::ssize(pairs), k_num_exchangeabilities);
  EXPECT_EQ(pairs[0].a, A); EXPECT_EQ(pairs[0].b, C);
  EXPECT_EQ(pairs[1].a, A); EXPECT_EQ(pairs[1].b, G);
  EXPECT_EQ(pairs[2].a, A); EXPECT_EQ(pairs[2].b, T);
  EXPECT_EQ(pairs[3].a, C); EXPECT_EQ(pairs[3].b, G);
  EXPECT_EQ(pairs[4].a, C); EXPECT_EQ(pairs[4].b, T);
  EXPECT_EQ(pairs[5].a, G); EXPECT_EQ(pairs[5].b, T);
}

TEST(Subst_model_test, reset_class_rates_matches_the_grouping) {
  auto model = Subst_model{};
  for (const auto& grouping : all_exchangeability_groupings()) {
    model.grouping = grouping;
    model.reset_class_rates();
    EXPECT_EQ(std::ssize(model.class_rate), grouping.num_classes()) << grouping.code();
    for (auto i = 0; i != k_num_exchangeabilities; ++i) {
      EXPECT_EQ(model.exchangeability(i), 1.0) << grouping.code();
    }
  }
  // Too few rates for the grouping is reported rather than read out of bounds.
  model.grouping = Exchangeability_grouping::from_code("012345");
  model.class_rate = {1.0};
  EXPECT_THROW(model.exchangeability(5), std::invalid_argument);
}

TEST(Subst_model_test, the_summary_names_the_free_exchangeabilities) {
  auto uneven = std::array<double, 4>{0.3, 0.2, 0.2, 0.3};
  // HKY85 reports its single free rate as kappa, the name the transition/transversion ratio has
  // carried since Delphy's original parameterization.
  EXPECT_EQ(subst_model_summary(make_model("010010", {1.0, 3.25}, uneven)), "kappa = 3.25, ");
  // Any other grouping names the members of each non-reference class.
  EXPECT_EQ(subst_model_summary(make_model("010020", {1.0, 2.5, 4.5}, uneven)),
            "rate(AG) = 2.5, rate(CT) = 4.5, ");
  // 012012 groups A-C with C-G and A-G with C-T; A-T and G-T form the reference class.
  EXPECT_EQ(subst_model_summary(make_model("012012", {2.0, 3.0, 1.0}, uneven)),
            "rate(AC/CG) = 2, rate(AG/CT) = 3, ");
  // JC69 and F81 have no free exchangeability at all.
  EXPECT_EQ(subst_model_summary(make_model("000000", {1.0}, uneven)), "");
}

TEST(Subst_model_test, the_summary_refuses_fewer_rates_than_the_grouping_needs) {
  auto uneven = std::array<double, 4>{0.3, 0.2, 0.2, 0.3};

  // The HKY shortcut reads the class of A-G directly, so one rate short of the grouping used to be
  // read past the end of the vector.
  auto short_hky = make_model("010010", {1.0}, uneven);
  try {
    subst_model_summary(short_hky);
    FAIL() << "expected a refusal";
  } catch (const std::invalid_argument& e) {
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("010010"));
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("2 relative rates"));
  }

  // So does the general path, which walks every class of the grouping.
  EXPECT_THROW(subst_model_summary(make_model("012345", {1.0, 2.0}, uneven)), std::invalid_argument);
  EXPECT_THROW(subst_model_summary(make_model("000000", {}, uneven)), std::invalid_argument);

  // More rates than classes is just as inconsistent and is refused the same way.
  EXPECT_THROW(subst_model_summary(make_model("000000", {1.0, 2.0}, uneven)), std::invalid_argument);

  // The refusal must not reach any model whose vector does match, from the single class of JC69 to
  // the six of GTR, so every grouping is summarized with the rates its own reset installs.
  for (const auto& grouping : all_exchangeability_groupings()) {
    auto model = make_model(grouping.code(), {}, uneven);
    model.reset_class_rates();
    EXPECT_NO_THROW(model.validate()) << grouping.code();
    EXPECT_NO_THROW(subst_model_summary(model)) << grouping.code();
    EXPECT_EQ(std::ssize(model.class_rate), grouping.num_classes()) << grouping.code();
  }
  EXPECT_EQ(subst_model_summary(make_model("000000", {1.0}, uneven)), "");
  EXPECT_EQ(subst_model_summary(make_model("012345", {1.0, 2.0, 3.0, 4.0, 5.0, 1.0}, uneven)),
            "rate(AC) = 1, rate(AG) = 2, rate(AT) = 3, rate(CG) = 4, rate(CT) = 5, ");
}

TEST(Subst_model_test, equal_frequencies_must_really_be_equal) {
  // A model whose name says equal frequencies but whose vector is skewed is a contradiction the
  // rate matrix cannot see: it is built from whatever pi_a holds, while the mode is what keeps the
  // frequencies out of every update, so the skewed vector would simply be frozen in place.
  auto skewed = std::array<double, 4>{0.4, 0.3, 0.2, 0.1};

  auto jc69 = make_model("000000", {1.0}, skewed);
  jc69.frequency_mode = Frequency_mode::equal;
  try {
    jc69.validate();
    FAIL() << "expected a refusal";
  } catch (const std::invalid_argument& e) {
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("'equal'"));
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("0.4"));
    EXPECT_THAT(std::string{e.what()}, testing::HasSubstr("0.1"));
  }

  auto k80 = make_model("010010", {1.0, 3.0}, skewed);
  k80.frequency_mode = Frequency_mode::equal;
  EXPECT_THROW(k80.validate(), std::invalid_argument);

  // A vector that sums to one well inside the tolerance of the sum check but is not exactly uniform
  // is the same contradiction, only harder to see.
  auto nearly = make_model("000000", {1.0}, {0.25 + 1e-12, 0.25 - 1e-12, 0.25, 0.25});
  nearly.frequency_mode = Frequency_mode::equal;
  EXPECT_THROW(nearly.validate(), std::invalid_argument);

  // The uniform vector itself passes in every mode.
  auto equal_pi = std::array<double, 4>{0.25, 0.25, 0.25, 0.25};
  for (auto mode : {Frequency_mode::equal, Frequency_mode::fixed, Frequency_mode::estimated}) {
    auto model = make_model("010010", {1.0, 3.0}, equal_pi);
    model.frequency_mode = mode;
    EXPECT_NO_THROW(model.validate()) << to_string(mode);
  }

  // Negative control: the skewed vector keeps its original meaning under the other two modes, where
  // it is exactly what the user asked for or what the sampler is free to move.
  for (auto mode : {Frequency_mode::fixed, Frequency_mode::estimated}) {
    auto model = make_model("000000", {1.0}, skewed);
    model.frequency_mode = mode;
    EXPECT_NO_THROW(model.validate()) << to_string(mode);

    auto k80_skewed = make_model("010010", {1.0, 3.0}, skewed);
    k80_skewed.frequency_mode = mode;
    EXPECT_NO_THROW(k80_skewed.validate()) << to_string(mode);
  }
}

TEST(Subst_model_test, every_construction_path_starts_from_equal_frequencies) {
  // A default-constructed model declares equal frequencies, so its vector has to be uniform.
  auto fresh = Subst_model{};
  EXPECT_EQ(fresh.frequency_mode, Frequency_mode::equal);
  for (auto a : k_all_real_seq_letters) { EXPECT_EQ(fresh.pi_a[a], 0.25) << to_char(a); }
  EXPECT_NO_THROW(fresh.validate());

  // Every name of the alias table, every grouping read as a code, and both frequency suffixes come
  // out of the parser already consistent.
  for (const auto& alias : subst_model_aliases()) {
    auto model = parse_subst_model(alias.name);
    EXPECT_NO_THROW(model.validate()) << alias.name;
    if (model.frequency_mode == Frequency_mode::equal) {
      for (auto a : k_all_real_seq_letters) { EXPECT_EQ(model.pi_a[a], 0.25) << alias.name; }
    }
  }
  for (const auto& grouping : all_exchangeability_groupings()) {
    EXPECT_NO_THROW(parse_subst_model(grouping.code()).validate()) << grouping.code();
    EXPECT_NO_THROW(parse_subst_model(grouping.code() + "+FQ").validate()) << grouping.code();
    EXPECT_NO_THROW(parse_subst_model(grouping.code() + "+FO").validate()) << grouping.code();
  }
  EXPECT_NO_THROW(parse_subst_model("HKY85+FQ").validate());
  EXPECT_NO_THROW(parse_subst_model("JC69+FO").validate());
}

}  // namespace delphy
