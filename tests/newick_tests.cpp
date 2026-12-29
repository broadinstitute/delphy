#include "newick.h"

#include <gtest/gtest.h>
#include <gmock/gmock.h>

#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "utree.h"

namespace delphy {

namespace {

using Token_kind = Newick_lexer::Token_kind;

auto parse_newick(std::string_view text) -> Newick_tree {
  auto is = std::istringstream{std::string{text}};
  auto parser = Newick_parser{is};
  return parser.parse_tree();
}

// All the tokens of `text`, stopping at the first INVALID token or at the end of input.
auto lex_all(std::string_view text) -> std::vector<std::pair<Token_kind, std::string>> {
  auto is = std::istringstream{std::string{text}};
  auto lexer = Newick_lexer{is};
  auto result = std::vector<std::pair<Token_kind, std::string>>{};
  while (lexer.next_token() != Token_kind::k_eof) {
    result.emplace_back(lexer.token_kind(), std::string{lexer.lexeme()});
    if (lexer.token_kind() == Token_kind::k_invalid) { break; }
  }
  return result;
}

}  // namespace

// --- Lexer ---

TEST(Newick_test, lex_numbers) {
  EXPECT_THAT(lex_all("1"), testing::ElementsAre(std::pair{Token_kind::k_number, "1"}));
  EXPECT_THAT(lex_all("1e-3,"), testing::ElementsAre(
      std::pair{Token_kind::k_number, "1e-3"},
      std::pair{Token_kind::k_comma, ","}));
  EXPECT_THAT(lex_all("+2.5E+2)"), testing::ElementsAre(
      std::pair{Token_kind::k_number, "+2.5E+2"},
      std::pair{Token_kind::k_right_paren, ")"}));
}

TEST(Newick_test, lex_numeric_prefix_of_a_label_is_not_a_number) {
  // A number token must span a whole token: "2A" is a single label, not the number 2
  // followed by the label "A".
  EXPECT_THAT(lex_all("2A"), testing::ElementsAre(std::pair{Token_kind::k_unquoted_label, "2A"}));
  EXPECT_THAT(lex_all("1x:"), testing::ElementsAre(
      std::pair{Token_kind::k_unquoted_label, "1x"},
      std::pair{Token_kind::k_colon, ":"}));
  EXPECT_THAT(lex_all("12.5.7,"), testing::ElementsAre(
      std::pair{Token_kind::k_unquoted_label, "12.5.7"},
      std::pair{Token_kind::k_comma, ","}));
  EXPECT_THAT(lex_all("1e-3e"), testing::ElementsAre(
      std::pair{Token_kind::k_unquoted_label, "1e-3e"}));
}

TEST(Newick_test, lex_labels_and_quotes) {
  EXPECT_THAT(lex_all("A_1"), testing::ElementsAre(std::pair{Token_kind::k_unquoted_label, "A_1"}));
  EXPECT_THAT(lex_all("'O''Brien; X'"), testing::ElementsAre(
      std::pair{Token_kind::k_quoted_label, "'O''Brien; X'"}));
  EXPECT_THAT(lex_all("'unterminated"), testing::ElementsAre(
      std::pair{Token_kind::k_invalid, "'unterminated"}));
}

TEST(Newick_test, lex_comments_and_attributes) {
  EXPECT_THAT(lex_all("A[a comment]:1"), testing::ElementsAre(
      std::pair{Token_kind::k_unquoted_label, "A"},
      std::pair{Token_kind::k_colon, ":"},
      std::pair{Token_kind::k_number, "1"}));
  EXPECT_THAT(lex_all("[&x=1]"), testing::ElementsAre(std::pair{Token_kind::k_attributes, "[&x=1]"}));
}

// --- Parser ---

TEST(Newick_test, simple_tree) {
  auto tree = parse_newick("(A:1.5,B:2)C:3;");

  ASSERT_THAT(std::ssize(tree), testing::Eq(3));
  auto root = tree.root;
  EXPECT_THAT(tree.at(root).parent, testing::Eq(k_no_node));
  EXPECT_THAT(tree.at(root).name, testing::Eq("C"));
  EXPECT_THAT(tree.at(root).branch_length, testing::DoubleEq(3.0));
  ASSERT_THAT(std::ssize(tree.at(root).children), testing::Eq(2));

  auto left = tree.at(root).children[0];
  auto right = tree.at(root).children[1];
  EXPECT_THAT(tree.at(left).parent, testing::Eq(root));
  EXPECT_THAT(tree.at(left).name, testing::Eq("A"));
  EXPECT_THAT(tree.at(left).branch_length, testing::DoubleEq(1.5));
  EXPECT_THAT(tree.at(right).parent, testing::Eq(root));
  EXPECT_THAT(tree.at(right).name, testing::Eq("B"));
  EXPECT_THAT(tree.at(right).branch_length, testing::DoubleEq(2.0));
}

TEST(Newick_test, tree_without_branch_lengths) {
  auto tree = parse_newick("(A,B)C;");

  auto root = tree.root;
  EXPECT_THAT(tree.at(root).name, testing::Eq("C"));
  EXPECT_THAT(tree.at(root).branch_length, testing::DoubleEq(0.0));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).name, testing::Eq("A"));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).branch_length, testing::DoubleEq(0.0));
}

TEST(Newick_test, quoted_label) {
  auto tree = parse_newick("'Hello';");

  EXPECT_THAT(tree.at(tree.root).name, testing::Eq("Hello"));
  EXPECT_THAT(tree.at(tree.root).branch_length, testing::DoubleEq(0.0));
}

TEST(Newick_test, quoted_labels_keep_specials_and_escaped_quotes) {
  auto tree = parse_newick("('O''Brien; X':3,'A (B)':1)'root label';");

  auto root = tree.root;
  EXPECT_THAT(tree.at(root).name, testing::Eq("root label"));
  ASSERT_THAT(std::ssize(tree.at(root).children), testing::Eq(2));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).name, testing::Eq("O'Brien; X"));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).branch_length, testing::DoubleEq(3.0));
  EXPECT_THAT(tree.at(tree.at(root).children[1]).name, testing::Eq("A (B)"));
  EXPECT_THAT(tree.at(tree.at(root).children[1]).branch_length, testing::DoubleEq(1.0));
}

TEST(Newick_test, quoted_label_with_node_and_branch_attributes) {
  auto tree = parse_newick("('A B'[&n=1]:[&b=2]0.5,C:1);");

  auto tip = tree.at(tree.root).children[0];
  EXPECT_THAT(tree.at(tip).name, testing::Eq("A B"));
  EXPECT_THAT(tree.at(tip).node_attributes, testing::UnorderedElementsAre(std::pair{"n", "1"}));
  EXPECT_THAT(tree.at(tip).branch_attributes, testing::UnorderedElementsAre(std::pair{"b", "2"}));
  EXPECT_THAT(tree.at(tip).branch_length, testing::DoubleEq(0.5));
}

TEST(Newick_test, labels_starting_with_a_digit) {
  // "007" keeps its leading zeros, and "2A" is a label and not a truncated number.
  auto tree = parse_newick("(007:1e-3,2A:2)95;");

  auto root = tree.root;
  EXPECT_THAT(tree.at(root).name, testing::Eq("95"));
  ASSERT_THAT(std::ssize(tree.at(root).children), testing::Eq(2));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).name, testing::Eq("007"));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).branch_length, testing::DoubleEq(1e-3));
  EXPECT_THAT(tree.at(tree.at(root).children[1]).name, testing::Eq("2A"));
  EXPECT_THAT(tree.at(tree.at(root).children[1]).branch_length, testing::DoubleEq(2.0));
}

TEST(Newick_test, mixed_labels_and_scientific_notation) {
  auto tree = parse_newick("(007:1e-3,2A:2,'O''Brien; X':3)95;");

  auto root = tree.root;
  EXPECT_THAT(tree.at(root).name, testing::Eq("95"));
  EXPECT_THAT(tree.at(root).branch_length, testing::DoubleEq(0.0));
  ASSERT_THAT(std::ssize(tree.at(root).children), testing::Eq(3));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).name, testing::Eq("007"));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).branch_length, testing::DoubleEq(1e-3));
  EXPECT_THAT(tree.at(tree.at(root).children[1]).name, testing::Eq("2A"));
  EXPECT_THAT(tree.at(tree.at(root).children[1]).branch_length, testing::DoubleEq(2.0));
  EXPECT_THAT(tree.at(tree.at(root).children[2]).name, testing::Eq("O'Brien; X"));
  EXPECT_THAT(tree.at(tree.at(root).children[2]).branch_length, testing::DoubleEq(3.0));
}

TEST(Newick_test, tokens_that_start_like_a_number_but_are_not_one_are_labels) {
  // Where the number stops before the end of the token, the whole token is an unquoted label, and
  // that holds even when no number parses at all.  '+', '-' and '.' are ordinary unquoted-label
  // characters in the grammar above, so ANTLR would lex "-x" as an UNQUOTED_LABEL too, NUMBER being
  // unable to match it; this lexer used to call such a token INVALID and reject the tree.  Branch
  // lengths are not widened by this, since the parser accepts only a NUMBER token there.
  auto tree = parse_newick("(a+b:1,-x:2)1.:3;");
  auto root = tree.root;
  EXPECT_THAT(tree.at(root).name, testing::Eq("1."));
  EXPECT_THAT(tree.at(root).branch_length, testing::DoubleEq(3.0));
  ASSERT_THAT(std::ssize(tree.at(root).children), testing::Eq(2));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).name, testing::Eq("a+b"));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).branch_length, testing::DoubleEq(1.0));
  EXPECT_THAT(tree.at(tree.at(root).children[1]).name, testing::Eq("-x"));
  EXPECT_THAT(tree.at(tree.at(root).children[1]).branch_length, testing::DoubleEq(2.0));

  auto signs = parse_newick("(-,+)-;");
  EXPECT_THAT(signs.at(signs.root).name, testing::Eq("-"));
  ASSERT_THAT(std::ssize(signs.at(signs.root).children), testing::Eq(2));
  EXPECT_THAT(signs.at(signs.at(signs.root).children[0]).name, testing::Eq("-"));
  EXPECT_THAT(signs.at(signs.at(signs.root).children[1]).name, testing::Eq("+"));

  // A sign on its own is a one-character label, never an empty lexeme
  EXPECT_THAT(lex_all("-x"), testing::ElementsAre(std::pair{Token_kind::k_unquoted_label, "-x"}));
  EXPECT_THAT(lex_all("1."), testing::ElementsAre(std::pair{Token_kind::k_unquoted_label, "1."}));
  EXPECT_THAT(lex_all("+"), testing::ElementsAre(std::pair{Token_kind::k_unquoted_label, "+"}));

  // A branch length still has to be a number
  EXPECT_THROW(parse_newick("(A:-x,B:2);"), std::runtime_error);
  EXPECT_THROW(parse_newick("(A:+,B:2);"), std::runtime_error);
}

TEST(Newick_test, comments_are_skipped) {
  auto tree = parse_newick("(A[a comment]:1,B:2)[another comment]C;");

  auto root = tree.root;
  EXPECT_THAT(tree.at(root).name, testing::Eq("C"));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).name, testing::Eq("A"));
  EXPECT_THAT(tree.at(tree.at(root).children[0]).node_attributes, testing::IsEmpty());
  EXPECT_THAT(tree.at(tree.at(root).children[0]).branch_length, testing::DoubleEq(1.0));
}

TEST(Newick_test, tree_node_and_branch_attributes) {
  auto tree = parse_newick("[&t=1](A[&n=2]:[&b=3]1,B:2)C;");

  EXPECT_THAT(tree.tree_attributes, testing::UnorderedElementsAre(std::pair{"t", "1"}));
  auto tip = tree.at(tree.root).children[0];
  EXPECT_THAT(tree.at(tip).node_attributes, testing::UnorderedElementsAre(std::pair{"n", "2"}));
  EXPECT_THAT(tree.at(tip).branch_attributes, testing::UnorderedElementsAre(std::pair{"b", "3"}));
  EXPECT_THAT(tree.at(tip).branch_length, testing::DoubleEq(1.0));
}

TEST(Newick_test, parses_the_newick_rendering_of_a_utree) {
  auto utree = Utree::make_empty(2);
  utree.add_arc(0, 1);
  utree.reset_focus(0);

  auto tree = parse_newick(utree_to_newick(utree));

  EXPECT_THAT(tree.at(tree.root).name, testing::Eq("t0"));
  ASSERT_THAT(std::ssize(tree.at(tree.root).children), testing::Eq(1));
  EXPECT_THAT(tree.at(tree.at(tree.root).children[0]).name, testing::Eq("t1"));
}

// --- Invalid input ---

TEST(Newick_test, rejects_unterminated_quoted_label) {
  EXPECT_THROW(parse_newick("('A:1,B:2);"), std::runtime_error);
  EXPECT_THROW(parse_newick("'A;"), std::runtime_error);
}

TEST(Newick_test, rejects_invalid_branch_lengths) {
  EXPECT_THROW(parse_newick("(A:1x,B:2);"), std::runtime_error);
  EXPECT_THROW(parse_newick("(A:x,B:2);"), std::runtime_error);
  EXPECT_THROW(parse_newick("(A:,B:2);"), std::runtime_error);
  EXPECT_THROW(parse_newick("(A:1.,B:2);"), std::runtime_error);
  EXPECT_THROW(parse_newick("(A:1e,B:2);"), std::runtime_error);
}

TEST(Newick_test, rejects_malformed_trees) {
  EXPECT_THROW(parse_newick("(A:1,B:2;"), std::runtime_error);
  EXPECT_THROW(parse_newick("(A:1,B:2)"), std::runtime_error);
  EXPECT_THROW(parse_newick("(A:1,B:2)C"), std::runtime_error);
  EXPECT_THROW(parse_newick("(A:1 B:2);"), std::runtime_error);
}

}  // namespace delphy
