#include <chrono>
#include <iostream>
#include <tuple>

#include "absl/container/flat_hash_map.h"
#include "absl/container/flat_hash_set.h"
#include "absl/log/initialize.h"
#include "SDL.h"
#include "SDL_ttf.h"

#include "mcc_tree.h"
#include "incremental_mcc_tree.h"
#include "io.h"
#include "phylo_tree_calc.h"
#include "poplar.h"
#include "beasty_input.h"
#include "beasty_output.h"
#include "dates.h"
#include "cmdline.h"
#include "api.h"
#include "run.h"

// Useful snippet from https://stackoverflow.com/a/42060129
#ifndef defer
struct defer_dummy {};
template <class F> struct deferrer { F f; ~deferrer() { f(); } };
template <class F> deferrer<F> operator*(defer_dummy, F f) { return {f}; }
#define DEFER_(LINE) zz_defer##LINE
#define DEFER(LINE) DEFER_(LINE)
#define defer auto DEFER(__LINE__) = defer_dummy{} *[&]()
#endif // defer


namespace delphy {

static Run *ui_run = nullptr;
static Node_vector<Node_index> leaf_index{};  // 0 for inner nodes, 1..N for original numbering of tree
static int64_t steps_per_refresh = 0;
static int mcc_refresh_freq = 1;

struct Timestamp {
  int64_t step;
  std::chrono::time_point<std::chrono::high_resolution_clock> time;
};
static std::deque<Timestamp> timestamps;
inline constexpr size_t k_max_timestamps = 10;

//static std::unique_ptr<Incremental_mcc_tree> incremental_mcc_tree;
static std::deque<std::shared_ptr<Phylo_tree>> tree_snapshots;
static std::vector<std::shared_ptr<Phylo_tree>> trees_in_mcc;
static size_t max_tree_snapshots = 20;
static Mcc_tree old_mcc_tree;
static Mcc_tree mcc_tree;
static bool mcc_nodes_are_mrcas = false;
static bool ladderize_tree = true;

// Set by anything that could change what is on screen (key presses, progress of the MCMC, window events that
// invalidate the picture), and cleared after every render.  Anything that changes the picture outside of those
// paths must set it, or the screen will not be redrawn.
static bool ui_dirty = true;

static Processed_cmd_line *cmd = nullptr;
static Beasty_log_output *ui_log_output = nullptr;
static Beasty_trees_output *ui_trees_output = nullptr;

static double t_min_x_axis = std::numeric_limits<double>::max();
static double t_max_x_axis = -std::numeric_limits<double>::max();
static double t_min_scale_bar, t_max_scale_bar;

static SDL_Window* sdl_window = nullptr;
static SDL_Renderer* sdl_renderer = nullptr;
static TTF_Font* ttf_font = nullptr;
static bool sdl_running = true;

// Coordinate transformations
//  Pixel coordinates for (x,y) are (round(ox + x*dx), round(oy + y*dy))
static int sdl_w;
static int sdl_h;
static float ox;
static float oy;
static float dx;
static float dy;
static auto px(double x) -> int { return static_cast<int>(std::round(ox + x*dx)); }
static auto py(double y) -> int { return static_cast<int>(std::round(oy + y*dy)); }

// Thin shim around SDL2 Renderer API for drawing using internal coordinates instead of pixels
auto color_3d(double r, double g, double b) -> void {
  SDL_SetRenderDrawColor(sdl_renderer,
                         static_cast<int>(std::round(r * 255.0)),
                         static_cast<int>(std::round(g * 255.0)),
                         static_cast<int>(std::round(b * 255.0)),
                         SDL_ALPHA_OPAQUE);
}

auto draw_line(double x1, double y1, double x2, double y2) -> void {
  SDL_RenderDrawLine(sdl_renderer, px(x1), py(y1), px(x2), py(y2));
}

// Line about 3 pixels wide (one pixel on either side of the line, both horizontally and vertically)
auto draw_thick_line(double x1, double y1, double x2, double y2) -> void {
  for (auto o = -1; o <= 1; ++o) {
    SDL_RenderDrawLine(sdl_renderer, px(x1) + o, py(y1), px(x2) + o, py(y2));
    SDL_RenderDrawLine(sdl_renderer, px(x1), py(y1) + o, px(x2), py(y2) + o);
  }
}

auto draw_rect(double x1, double y1, double x2, double y2) -> void {
  auto r = SDL_Rect{
    .x = px(x1),
    .y = py(y1),
    .w = px(x2) - px(x1),
    .h = py(y2) - py(y1)
  };
  SDL_RenderDrawRect(sdl_renderer, &r);
}

auto fill_rect(double x1, double y1, double x2, double y2) -> void {
  auto r = SDL_Rect{
    .x = px(x1),
    .y = py(y1),
    .w = px(x2) - px(x1),
    .h = py(y2) - py(y1)
  };
  SDL_RenderFillRect(sdl_renderer, &r);
}

// Filled circle centered at (x, y) in internal coordinates, with a radius in pixels so it stays round regardless of
// the (usually different) horizontal and vertical scales
auto fill_circle(double x, double y, double radius_in_px) -> void {
  auto cx = px(x);
  auto cy = py(y);
  auto r = static_cast<int>(std::round(radius_in_px));
  for (auto row = -r; row <= r; ++row) {
    auto half_width = static_cast<int>(std::round(std::sqrt(static_cast<double>(r * r - row * row))));
    SDL_RenderDrawLine(sdl_renderer, cx - half_width, cy + row, cx + half_width, cy + row);
  }
}

auto draw_text(const char* text, int x_in_px, int y_in_px) -> void {
  if (ttf_font == nullptr) { return; }

  auto color = SDL_Color{};
  SDL_GetRenderDrawColor(sdl_renderer, &color.r, &color.g, &color.b, &color.a);
  
  auto surface = TTF_RenderText_Solid(ttf_font, text, color);
  if (surface == nullptr) {
    std::cerr << absl::StreamFormat("Failed to render text: %s\n", TTF_GetError());
    return;
  }
  defer { SDL_FreeSurface(surface); };

  auto texture = SDL_CreateTextureFromSurface(sdl_renderer, surface);
  if (texture == nullptr) {
    std::cerr << absl::StreamFormat("Failed to convert text surface to texture: %s\n", SDL_GetError());
    return;
  }
  defer { SDL_DestroyTexture(texture); };

  auto r = SDL_Rect{
    .x = x_in_px,
    .y = y_in_px,
    .w = surface->w,
    .h = surface->h
  };
  
  SDL_RenderCopy(sdl_renderer, texture, NULL, &r);
}

// Temporarily restrict drawing to panel `index` (0-based) out of `num_panels` equal-width vertical strips
// of the window
struct Panel_scope {
  float saved_ox;
  float saved_dx;

  Panel_scope(int index, int num_panels) : saved_ox{ox}, saved_dx{dx} {
    dx /= static_cast<float>(num_panels);
    ox += static_cast<float>(index) * dx;
  }
  ~Panel_scope() {
    ox = saved_ox;
    dx = saved_dx;
  }
  Panel_scope(const Panel_scope&) = delete;
  auto operator=(const Panel_scope&) -> Panel_scope& = delete;
};

static auto rescale_axes() {
  const auto& tree = ui_run->tree();
  t_min_scale_bar = std::numeric_limits<double>::max();
  t_max_scale_bar = -std::numeric_limits<double>::max();

  for (const auto& node : index_order_traversal(tree)) {
    auto t = tree.at(node).t;
    auto t_min = double{tree.at(node).t_min};
    auto t_max = double{tree.at(node).t_max};
    t_min_x_axis = std::min(t, t_min_x_axis);
    t_max_x_axis = std::max(t, t_max_x_axis);
    if (tree.at(node).is_tip()) {
      t_min_scale_bar = std::min(t_min, t_min_scale_bar);
      t_max_scale_bar = std::max(t_max, t_max_scale_bar);
    }
  }
}

template<typename T>
static auto canonicalize_tree(T& tree) -> void {
  struct Accum {
    double min = 0.0;
    double sum = 0.0;
    double count = 0.0;
    double avg() const { return sum / count; }
  };

  // First, calculate for each node the average index of all its tips
  auto canonicalize_result = Node_vector<Accum>(std::ssize(tree), Accum{});
  for (const auto& node : post_order_traversal(tree)) { // postorder to accumulate from tips to root
    if (tree.at(node).is_tip()) {
      canonicalize_result[node] =
          Accum{static_cast<double>(node), static_cast<double>(node), 1.0};
    } else {
      auto& this_result = canonicalize_result[node];
      this_result = {std::numeric_limits<double>::max(), 0.0, 0.0};
      for (const auto& child : tree.at(node).children) {
        this_result.min = std::min(this_result.min, canonicalize_result[child].min);
        this_result.sum += canonicalize_result[child].sum;
        this_result.count += canonicalize_result[child].count;
      }
    }
  }

  // Now sort children of each inner node to appear in increasing avg index
  for (const auto& node : pre_order_traversal(tree)) {  // pre-order because we mutate child indices!
    if (tree.at(node).is_inner_node()) {
      auto swap_cond = false;
      if (ladderize_tree) {
        const auto& acc_left = canonicalize_result[tree.at(node).left_child()];
        const auto& acc_right = canonicalize_result[tree.at(node).right_child()];
        swap_cond =
            (acc_left.count > acc_right.count) ||
            ((acc_left.count == acc_right.count) && (acc_left.min > acc_right.min));
      } else {
        swap_cond = canonicalize_result[tree.at(node).left_child()].avg() >
            canonicalize_result[tree.at(node).right_child()].avg();
      }
      if (swap_cond) {
        tree.at(node).children = {tree.at(node).right_child(), tree.at(node).left_child()};
      }
    }
  }
}

template<typename T>
static auto position_tree_nodes(const T& tree) -> Node_vector<double> {
  // We want the height of the tree to be 0.9 of the height of the window,
  // and each tip is separated from the next by `space_between_tips`
  auto num_tips = (std::ssize(tree) + 1) / 2;
  auto space_between_tips = 0.9 / (num_tips - 1);

  auto result = Node_vector<double>(std::ssize(tree), 0.0);
  auto next_y = 0.05;
  for (const auto& node : post_order_traversal(tree)) {  // postorder to accumulate from tips to root
    if (tree.at(node).is_tip()) {
      result[node] = next_y;
      next_y += space_between_tips;
    } else {
      result[node] =
          0.5 * (result[tree.at(node).left_child()] + result[tree.at(node).right_child()]);
    }
  }
  return result;
}

static auto x_for(double t) -> double {
  auto x = 0.05 + 0.90 * (t - t_min_x_axis) / (t_max_x_axis - t_min_x_axis);
  return x;
}

static auto render_tree() -> void {
  auto& tree = ui_run->tree();

  color_3d(0.0, 0.0, 0.0);  // black lines

  rescale_axes();

  draw_line(x_for(t_min_scale_bar), 0.03,
            x_for(t_max_scale_bar), 0.03);

  canonicalize_tree(tree);
  auto node_ys = position_tree_nodes(tree);

  // Draw current tree
  static auto partition_colors = std::vector<std::array<double, 3>>{
      {0.0, 0.0, 0.0},
      {1.0, 0.0, 0.0},
      {0.0, 1.0, 0.0},
      {0.0, 0.0, 1.0}
  };
  for (const auto& node : index_order_traversal(tree)) {

    auto partition_index = ui_run->partition().tree_index_to_partition_index()[node];
    auto color_index = partition_index % std::ssize(partition_colors);
    auto [r,g,b] = partition_colors[color_index];
    color_3d(r, g, b);

    if (node != tree.root) {
      draw_line(x_for(tree.at(node).t), node_ys[node],
                x_for(tree.at_parent_of(node).t), node_ys[node]);
    }
    if (tree.at(node).is_inner_node()) {
      draw_line(x_for(tree.at(node).t), node_ys[tree.at(node).left_child()],
                x_for(tree.at(node).t), node_ys[tree.at(node).right_child()]);
    }
  }

  // Draw tips
  auto max_leaf_index = std::ranges::max(leaf_index);
  for (const auto& node : index_order_traversal(tree)) {
    if (tree.at(node).is_tip()) {
      auto half_side = 0.0025;

      // Make uncertain tips stand out
      if (tree.at(node).t_min != tree.at(node).t_max) {
        half_side *= 3;
      }
      
      auto cx = x_for(tree.at(node).t);
      auto cy = node_ys[node];

      auto N = max_leaf_index;
      auto c = static_cast<double>(leaf_index[node]) / N;
      color_3d(0.0, 1.0 * (1 - c), 1.0 * c);

      fill_rect(cx - half_side, cy - half_side,
                cx + half_side, cy + half_side);
    }
  }

  // Draw mutations
  const auto& evo = ui_run->evo();
  for (const auto& node : index_order_traversal(tree)) {
    for (const auto& m : tree.at(node).mutations) {
      auto cx = x_for(m.t);
      auto cy = node_ys[node];
      auto beta = evo.partition_for_site[m.site];
      auto mut_radius = 0.001;
      if (beta == 0) {
        color_3d(1.0, 0.0, 0.0);  // mutations in red
      } else {
        color_3d(0.0, 0.0, 1.0);  // mutations in partitions other than 0 in blue
        mut_radius *= 5;
      }
      fill_rect(cx - mut_radius, cy - mut_radius,
                cx + mut_radius, cy + mut_radius);
    }
  }

  // Draw missations
  auto missation_radius = 0.002;
  color_3d(0.0, 1.0, 0.0);  // missations in green
  for (const auto& node : index_order_traversal(tree)) {
    if (not tree.at(node).missations.empty()) {
      auto t = (node == tree.root ? tree.at(node).t : tree.at_parent_of(node).t);
      auto cx = x_for(t);
      auto cy = node_ys[node];

      fill_rect(cx - missation_radius, cy - missation_radius,
                cx + missation_radius, cy + missation_radius);
    }
  }

  // // Draw num_active_parts
  // auto y_min = 0.02;
  // auto y_scale = 0.02 / std::ssize(ui_run->partition().parts());

  // glBegin(GL_LINES);
  // glColor3d(0.0, 0.0, 0.0);
  // glVertex2d(x_for(ui_run->coalescent_prior_.t_ref_), y_min);
  // glVertex2d(x_for(ui_run->coalescent_prior_.t_ref_), 0.05);
  // glEnd();

  // for (auto p = 0; p != std::ssize(ui_run->partition().parts()); ++p) {
  //   const auto& vscp = ui_run->coalescent_prior_parts_.at(p);
  //   auto num_cells = std::ssize(vscp.num_active_parts_);

  //   auto color_index = p % std::ssize(partition_colors);
  //   auto [r,g,b] = partition_colors[color_index];
  //   glColor3d(r, g, b);

  //   glBegin(GL_LINE_STRIP);
  //   glVertex2d(x_for(vscp.t_ref_), y_min);

  //   for (auto cell = 0; cell != num_cells; ++cell) {
  //     auto t_max = vscp.t_ref_ - cell*vscp.t_step_;
  //     auto t_min = t_max - vscp.t_step_;

  //     auto y = y_min + y_scale*vscp.num_active_parts_[cell];
  //     glVertex2d(x_for(t_max), y);
  //     glVertex2d(x_for(t_min), y);
  //   }

  //   glVertex2d(x_for(vscp.t_ref_ - num_cells*vscp.t_step_), y_min);
  //   glEnd();
  // }
}


static auto render_mcc() -> void {
  canonicalize_tree(mcc_tree);
  auto node_ys = position_tree_nodes(mcc_tree);

  if (std::ssize(mcc_tree) > 0) {
    // Calculate tMRCA distribution of root
    auto root = mcc_tree.root;
    auto tmrcas = std::vector<double>{};
    for (auto i = 0; i != mcc_tree.num_base_trees(); ++i) {
      const auto& base_tree = *mcc_tree.base_trees()[i];
      auto corresponding_node = corresponding_node_to(mcc_tree, root, i);
      tmrcas.push_back(base_tree.at(corresponding_node).t);
    }
    auto sum_t = 0.0;
    auto sum_t_2 = 0.0;
    for (auto t : tmrcas) {
      sum_t += t;
      sum_t_2 += t * t;
    }
    auto mean_t = sum_t / tmrcas.size();
    auto mean_t2 = sum_t_2 / tmrcas.size();
    auto var_t = mean_t2 - mean_t * mean_t;
    auto std_t = std::sqrt(var_t);

    auto bin_width = std::max(0.01, 3 * std_t / std::sqrt(tmrcas.size()));

    auto num_bins = 40;
    auto min_bin = mean_t - (num_bins / 2) * bin_width;
    auto bin_for = [min_bin, bin_width](double t) {
      return std::floor((t - min_bin) / bin_width);
    };

    auto bin_freqs = std::vector<double>(num_bins, 0.0);
    for (auto t : tmrcas) {
      auto bin = bin_for(t);
      if (0 <= bin && bin < num_bins) {
        bin_freqs[bin] += 1.0 / tmrcas.size();
      }
    }

    for (auto bin = 0; bin < num_bins; ++bin) {
      auto bin_left = x_for(min_bin + bin * bin_width);
      auto bin_right = x_for(min_bin + (bin+1) * bin_width);

      color_3d(0.5, 0.5, 0.5);
      fill_rect(bin_left, 0.04,
                bin_right, 0.04 + 3 * bin_freqs[bin] / bin_width);
    }
  }

  // Axis
  color_3d(0.0, 0.0, 0.0);  // black lines

  draw_line(x_for(t_min_scale_bar), 0.03,
            x_for(t_max_scale_bar), 0.03);

  // Pick time to display
  auto t_for = [&](const auto& node) -> double {
    return mcc_nodes_are_mrcas ? mcc_tree.at(node).t_mrca() : mcc_tree.at(node).t();
  };

  // Draw current tree
  for (const auto& node : index_order_traversal(mcc_tree)) {
    if (node != mcc_tree.root) {
      draw_line(x_for(t_for(node)), node_ys[node],
                x_for(t_for(mcc_tree.at(node).parent)), node_ys[node]);
    }
    if (mcc_tree.at(node).is_inner_node()) {
      draw_line(x_for(t_for(node)), node_ys[mcc_tree.at(node).left_child()],
                x_for(t_for(node)), node_ys[mcc_tree.at(node).right_child()]);
    }
  }

  // Draw tips
  auto max_leaf_index = std::ranges::max(leaf_index);
  for (const auto& node : index_order_traversal(mcc_tree)) {
    if (mcc_tree.at(node).is_tip()) {
      auto half_side = 0.0025;
      auto cx = x_for(t_for(node));
      auto cy = node_ys[node];

      auto N = max_leaf_index;
      auto c = static_cast<double>(leaf_index[node]) / N;
      color_3d(0.0, 1.0 * (1 - c), 1.0 * c);

      fill_rect(cx - half_side, cy - half_side,
                cx + half_side, cy + half_side);
    }
  }
}

static auto render_pop_curve() -> void {
  rescale_axes();

  auto gamma_max = 12.0;
  auto y_min = 0.90;
  auto y_scale = 0.10 / gamma_max;
  
  const auto& N_c = ui_run->coalescent_prior().popsize_bars();
  auto C = std::ssize(N_c);
  
  // Target exponential for sims: N(t) = N_0 exp(g (t - t0)),
  // where N_0 = 6.0 years              = 6*365 days,
  //         g = 10.0 e-foldings / year = 10/365.0 e-foldings / day
  //        t0 = 2024-07-31
  auto N_0 = 6.0 * 365;
  auto g = 10.0 / 365;
  auto t0 = parse_iso_date("2024-07-31");
  
  color_3d(0.0, 0.5, 0.0);

  auto t_min = ui_run->coalescent_prior().cell_lbound(0);
  auto t_max = ui_run->coalescent_prior().cell_lbound(C-1);
  draw_line(x_for(t_min), y_min + y_scale * (std::log(N_0) + g * (t_min - t0)),
            x_for(t_max), y_min + y_scale * (std::log(N_0) + g * (t_max - t0)));

  // Target constant for sims: N(t) = N_0
  // where N_0 = 2.0 years              = 2*365 days,
  auto N_0_const = 2.0 * 365;
  
  color_3d(0.0, 0.5, 0.0);

  draw_line(x_for(t_min), y_min + y_scale * (std::log(N_0_const)),
            x_for(t_max), y_min + y_scale * (std::log(N_0_const)));

  if (ui_run->skygrid_low_gamma_barrier_enabled()) {
    // Barrier on low N(t) is quadratic: for each gamma_k, values below `loc`, measured in multiples of `scale`, accumulate a quadratic penalty that is 1 when `loc - gamma == scale`
    const auto barrier_loc = ui_run->skygrid_low_gamma_barrier_loc();
    const auto barrier_scale = ui_run->skygrid_low_gamma_barrier_scale();
    
    color_3d(1.0, 0.0, 0.0);
    draw_line(x_for(t_min), y_min + y_scale * barrier_loc,
              x_for(t_max), y_min + y_scale * barrier_loc);
    draw_line(x_for(t_min), y_min + y_scale * (barrier_loc - barrier_scale),
              x_for(t_max), y_min + y_scale * (barrier_loc - barrier_scale));
  }

  // Actual pop curve
  color_3d(0.0, 0.0, 0.0);  // black lines

  draw_line(x_for(ui_run->coalescent_prior().cell_ubound(C-1)), y_min,
            x_for(ui_run->coalescent_prior().cell_ubound(C-1)), y_min + y_scale * gamma_max);
  draw_line(x_for(ui_run->coalescent_prior().cell_lbound(0)), y_min,
            x_for(ui_run->coalescent_prior().cell_ubound(C-1)), y_min);

  for (auto c = 0; c != C; ++c) {
    auto a = ui_run->coalescent_prior().cell_lbound(c);
    auto b = ui_run->coalescent_prior().cell_ubound(c);
    auto gamma = std::log(N_c[c]);

    auto y = y_min + y_scale * gamma;

    draw_line(x_for(a), y,
              x_for(b), y);
  }

  // Overlay k(t): the number of active lineages through time in the live MCMC tree.
  // Each non-root branch covers [parent.t, node.t], contributing +1 to k over that span.  We
  // build a step function by placing a +1 event where each branch starts and a -1 event where it
  // ends, sweep left-to-right accumulating k, and plot log(k) on the same axis as gamma=log(N).
  // The whole curve is shifted vertically by a typical timescale T / 2 N, which is what you'd
  // expect if the effective branch length penalty rate gamma(t) = k(t) / 2 N(t) where constant,
  // and equal to N / T (i.e., ML result for a pure Yule model).  Here, N is the number of tips,
  // while N(t) is the population curve.
  const auto& tree = ui_run->tree();
  auto events = std::vector<std::pair<double, int>>{};  // (time, +1 branch start / -1 branch end)
  for (const auto& node : index_order_traversal(tree)) {
    if (node != tree.root) {
      events.push_back({tree.at_parent_of(node).t, +1});
      events.push_back({tree.at(node).t, -1});
    }
  }
  if (not events.empty()) {
    std::ranges::sort(events, [](const auto& a, const auto& b) { return a.first < b.first; });

    auto timescale = calc_T(tree) / tree.size();  // See above
    auto y_for_k = [&](int k) { return y_min + y_scale * (std::log(static_cast<double>(k) * timescale)); };

    // k(t) staircase in orange
    color_3d(1.0, 0.5, 0.0);
    auto k = 0;
    auto prev_t = events.front().first;
    for (const auto& [t, delta] : events) {
      if (k >= 1) {
        draw_line(x_for(prev_t), y_for_k(k), x_for(t), y_for_k(k));  // horizontal run at current k
      }
      auto new_k = k + delta;
      if (k >= 1 && new_k >= 1) {
        draw_line(x_for(t), y_for_k(k), x_for(t), y_for_k(new_k));   // vertical jump by delta
      }
      k = new_k;
      prev_t = t;
    }
  }
}

// Blob tree panels
// ================
//
// Two panels draw a tree of blobs (see poplar.h):
//  - the blob tree of the current posterior tree, and
//  - the summary blob tree, which keeps only the blobs of that blob tree whose fingerprints have high posterior
//    support, and compacts the others away.
// They are always shown or hidden together (see the 'f' key).
//
// The posterior support of blob fingerprints is accumulated, one blob tree at a time, by `blob_support_aggregator`.
// It is fed with the same posterior trees that are used to build the MCC tree, i.e., the tree snapshots taken after
// each refresh: it gets the blob tree of each new snapshot, and it is reset whenever the snapshots are (see
// `clear_tree_snapshots()`).  Unlike the MCC tree, which only uses the latest `max_tree_snapshots` snapshots, it does
// not forget old snapshots, since remembering them is cheap.
//
// Both panels are drawn from a `Blob_view`, a private cache with everything needed to draw a tree of blobs.  The views
// are refreshed by `refresh_blob_views()` whenever the current posterior tree changes, so rendering never has to look
// at the live tree.
//
// Nothing about the layout depends on the tips contained in the blobs: tips can migrate from one blob to another
// between consecutive blob trees, which would make the picture jump around for no good reason.  The layout depends
// only on the structure of the tree of blobs and on blob fingerprints.

// A blob in a `Blob_view`
struct Blob_view_node : public Nary_node {
  Blob_fingerprint fingerprint = k_empty_blob_fingerprint;
  double t_lo = 0.0;              // Time at which the blob starts, derived from its member nodes and branches
  int depth = 0;                  // Depth in the tree of blobs, relative to the blob containing the reference tip
  int num_descendant_blobs = 0;   // Blobs strictly below this one (used for ladderizing)
  double y = 0.0;                 // Vertical position
  std::array<double, 3> color{};  // Derived from the blob's fingerprint (so equal sequences get equal colors)
  bool is_pseudoroot = false;     // Pseudoroot of a summary blob tree (stands for several blobs, has no fingerprint)

  // Blob tree views only (see `mark_blob_view_posterior()`); the defaults make the blob look ordinary
  double support = 1.0;           // Posterior support of the blob's fingerprint
  bool is_rooty = false;          // Fingerprint is one of the rooty blobs (root support adds up to the threshold)
  bool is_in_mst = false;         // Pseudoroot blob: in the MST that joins the rooty blobs and the root blob
};

// A tree of blobs ready to draw.  Blob indices are those of the blob tree (or summary blob tree) that the view was
// made from.  The children of each blob are sorted for display.
struct Blob_view : public Tree<Blob_view_node> {
  using Tree::Tree;

  int num_leaf_blobs = 0;

  // Summary blob trees only: the blobs folded into the pseudoroot, and the pseudoroot's (root) support
  int num_pseudoroot_blobs = 0;
  double pseudoroot_support = 0.0;
};

// What the x axis of the blob panels means:
//  - time: each blob is drawn at the time it starts, aligned with the other panels
//  - depth: each blob is drawn at its depth in the tree of blobs, with equally spaced depths (the classic cladogram
//    view)
enum class Blob_x_axis { time, depth };

static Blob_view blob_view;          // Blob tree of the current posterior tree
static Blob_view summary_blob_view;  // Summary blob tree (empty if no posterior trees have been aggregated yet)
static Blob_support_aggregator blob_support_aggregator;

// Thresholds for the posterior support of blobs and for the root support of rooty blobs
static constexpr double k_posterior_support_threshold = 0.99;
static constexpr double k_root_support_threshold = 0.95;

// The start time of a blob (see `blob_start_time()`) depends on the posterior tree it's in, so summed start times are
// accumulated by fingerprint, alongside the posterior supports, to show mean start times.  (A fingerprint that occurs in
// several blobs of the same blob tree contributes all of them, which is fine for a mean.)
struct Blob_start_time_stats {
  double sum = 0.0;
  int count = 0;
};
static absl::flat_hash_map<Blob_fingerprint, Blob_start_time_stats> blob_start_time_stats;

static bool show_blob_tree = true;  // Shows or hides both the blob tree panel and the summary blob tree panel
static auto blob_x_axis = Blob_x_axis::time;

// Depths in a tree of blobs are measured relative to the blob containing a fixed reference tip (the first tip in the
// input), which therefore always has depth 0.  (Measuring depths from the root blob instead would make every depth
// fluctuate whenever the root blob does.)  The root blob then has a negative depth, and both it and the maximum
// depth of the tree of blobs still fluctuate from one posterior tree to the next, which would make the depth axis
// breathe distractingly.  Instead, the depth axis spans the lowest and highest depths observed so far (low and high
// watermarks, kept separately for each panel), which are reset whenever the time scale is rescaled (see the 's' key).
struct Blob_depth_watermarks {
  int low = 0;
  int high = 0;
};
static Blob_depth_watermarks blob_watermarks;
static Blob_depth_watermarks summary_blob_watermarks;

static auto blob_leaf_spacing(const Blob_view& view) -> double {
  return (view.num_leaf_blobs > 1) ? 0.9 / (view.num_leaf_blobs - 1) : 0.0;
}

// The reference tip is the first tip in the input (and so the first tip in index order)
static auto first_tip_of(const Phylo_tree& tree) -> Node_index {
  for (const auto& node : index_order_traversal(tree)) {
    if (tree.at(node).is_tip()) {
      return node;
    }
  }
  CHECK(false) << "Tree has no tips";
  return k_no_node;
}

// A blob starts at the earliest time of the nodes and branches behind it.  A child blob starts where its parent's
// region ends, so it never starts before its parent.
static auto blob_start_time(const Phylo_tree& tree, const Blob_node& blob) -> double {
  auto t_lo = std::numeric_limits<double>::max();
  for (const auto& node : blob.nodes) {
    t_lo = std::min(t_lo, tree.at(node).t);
  }
  for (const auto& branch : blob.branches) {
    t_lo = std::min(t_lo, tree.at_parent_of(branch).t);
  }
  return t_lo;
}

// Add the blob tree of `tree` as a new posterior sample to the posterior supports and the mean start times
static auto accumulate_blob_tree(const Phylo_tree& tree, const Blob_tree& blob_tree) -> void {
  blob_support_aggregator.add_blob_tree(blob_tree);
  for (const auto& blob : index_order_traversal(blob_tree)) {
    const auto& b = blob_tree.at(blob);
    auto& stats = blob_start_time_stats[b.fingerprint];
    stats.sum += blob_start_time(tree, b);
    ++stats.count;
  }
}

static auto reset_blob_posterior() -> void {
  blob_support_aggregator = Blob_support_aggregator{};
  blob_start_time_stats.clear();
}

// Mean start time over all the posterior samples where the blob's fingerprint was seen, or the blob's own start time in
// `tree` (which `blob` belongs to) if it has not been seen in any
static auto mean_blob_start_time(const Phylo_tree& tree, const Blob_node& blob) -> double {
  auto it = blob_start_time_stats.find(blob.fingerprint);
  return (it != blob_start_time_stats.end()) ? it->second.sum / it->second.count : blob_start_time(tree, blob);
}

// Fingerprints are good hashes, so any 3 of their bytes make a good color (keeping away from white)
static auto blob_color(Blob_fingerprint fingerprint) -> std::array<double, 3> {
  auto channel = [fingerprint](int shift) {
    return 0.15 + 0.70 * static_cast<double>((fingerprint >> shift) & 0xFF) / 255.0;
  };
  return {channel(0), channel(8), channel(16)};
}

// Fill in everything in `view` that is derived from its structure, given that the structure (root, parents and
// children), and the fingerprints, start times and colors of its blobs are already set.  `reference_blob` is the blob
// containing the reference tip.
static auto layout_blob_view(Blob_view& view, Blob_index reference_blob, Blob_depth_watermarks& watermarks) -> void {
  // Depth: first from the root blob, then shifted so that the reference blob has depth 0, and finally update the low
  // and high watermarks of depths observed
  for (const auto& blob : pre_order_traversal(view)) {
    view.at(blob).depth = (blob == view.root) ? 0 : view.at(view.at(blob).parent).depth + 1;
  }

  auto reference_depth = view.at(reference_blob).depth;
  for (const auto& blob : index_order_traversal(view)) {
    view.at(blob).depth -= reference_depth;
    watermarks.low = std::min(watermarks.low, view.at(blob).depth);
    watermarks.high = std::max(watermarks.high, view.at(blob).depth);
  }

  // Number of descendant blobs, and number of leaf blobs
  view.num_leaf_blobs = 0;
  for (const auto& blob : post_order_traversal(view)) {
    const auto& children = view.at(blob).children;
    auto num_descendant_blobs = 0;
    for (const auto& child : children) {
      num_descendant_blobs += 1 + view.at(child).num_descendant_blobs;
    }
    view.at(blob).num_descendant_blobs = num_descendant_blobs;
    if (children.empty()) {
      ++view.num_leaf_blobs;
    }
  }

  // Ladderize: smaller subtrees first.  Break ties using the blob fingerprints (arbitrary but stable across
  // different trees of blobs), and, for sibling blobs with equal fingerprints, blob indices (arbitrary, but
  // deterministic within a tree of blobs)
  for (const auto& blob : index_order_traversal(view)) {
    std::ranges::sort(view.at(blob).children, [&](Blob_index a, Blob_index b) {
      return
          std::tuple{view.at(a).num_descendant_blobs, view.at(a).fingerprint, a} <
          std::tuple{view.at(b).num_descendant_blobs, view.at(b).fingerprint, b};
    });
  }

  // Vertical positions: leaf blobs are evenly spaced, inner blobs sit at the mean of their children
  auto next_y = (view.num_leaf_blobs > 1) ? 0.05 : 0.5;
  for (const auto& blob : post_order_traversal(view)) {
    const auto& children = view.at(blob).children;
    if (children.empty()) {
      view.at(blob).y = next_y;
      next_y += blob_leaf_spacing(view);
    } else {
      auto sum_y = 0.0;
      for (const auto& child : children) {
        sum_y += view.at(child).y;
      }
      view.at(blob).y = sum_y / static_cast<double>(std::ssize(children));
    }
  }
}

// View of `blob_tree`, which must have been derived from `tree`
static auto make_blob_view(
    const Phylo_tree& tree,
    const Blob_tree& blob_tree,
    Blob_depth_watermarks& watermarks)
    -> Blob_view {

  auto view = Blob_view(blob_tree.size());
  view.root = blob_tree.root;
  for (const auto& blob : index_order_traversal(blob_tree)) {
    const auto& b = blob_tree.at(blob);
    auto& node = view.at(blob);
    node.parent = b.parent;
    node.children = b.children;
    node.fingerprint = b.fingerprint;
    node.t_lo = blob_start_time(tree, b);
    node.color = blob_color(b.fingerprint);
  }

  layout_blob_view(view, blob_tree.node_2_blob[first_tip_of(tree)], watermarks);
  return view;
}

// View of `summary_blob_tree`, which was derived with `topology_tree` as its topology tree, which in turn must have
// been derived from `tree`.  Nothing in the view refers back to any of them.
static auto make_summary_blob_view(
    const Phylo_tree& tree,
    const Blob_tree& topology_tree,
    const Summary_blob_tree& summary_blob_tree,
    Blob_depth_watermarks& watermarks)
    -> Blob_view {

  auto view = Blob_view(summary_blob_tree.size());
  view.root = summary_blob_tree.root;
  view.num_pseudoroot_blobs = std::ssize(summary_blob_tree.pseudoroot_blobs);
  view.pseudoroot_support = summary_blob_tree.posterior_support_of(summary_blob_tree.root);
  auto blob_2_summary_blob = absl::flat_hash_map<Blob_index, Summary_blob_index>{};
  for (const auto& summary_blob : index_order_traversal(summary_blob_tree)) {
    const auto& sb = summary_blob_tree.at(summary_blob);
    auto& node = view.at(summary_blob);
    node.parent = sb.parent;
    node.children = sb.children;
    node.fingerprint = summary_blob_tree.fingerprint_of(summary_blob);
    if (summary_blob == summary_blob_tree.root) {
      // The pseudoroot stands for all of the pseudoroot blobs: it starts when the earliest one does (on average), and
      // is drawn in black, since it has no fingerprint
      node.is_pseudoroot = true;
      node.t_lo = std::numeric_limits<double>::max();
      for (const auto& blob : summary_blob_tree.pseudoroot_blobs) {
        node.t_lo = std::min(node.t_lo, mean_blob_start_time(tree, topology_tree.at(blob)));
        blob_2_summary_blob[blob] = summary_blob;
      }
      node.color = {0.0, 0.0, 0.0};
    } else {
      node.t_lo = mean_blob_start_time(tree, topology_tree.at(sb.blob));
      node.color = blob_color(node.fingerprint);
      blob_2_summary_blob[sb.blob] = summary_blob;
    }
  }

  // The reference blob is the nearest kept blob at or above the one with the reference tip, where all the pseudoroot
  // blobs count as the pseudoroot (the donor's root blob is a pseudoroot blob, so this terminates)
  auto reference_blob = topology_tree.node_2_blob[first_tip_of(tree)];
  while (not blob_2_summary_blob.contains(reference_blob)) {
    reference_blob = topology_tree.at(reference_blob).parent;
  }

  layout_blob_view(view, blob_2_summary_blob.at(reference_blob), watermarks);
  return view;
}

// Fill in the posterior information of a view of `blob_tree` (see `Blob_view_node`): the support of each blob's
// fingerprint, which blobs are rooty, and which blobs are in the MST (the pseudoroot blobs of `summary_blob_tree`, which
// was derived with `blob_tree` as its topology tree)
static auto mark_blob_view_posterior(
    Blob_view& view,
    const Blob_tree& blob_tree,
    const Summary_blob_tree& summary_blob_tree)
    -> void {
  const auto rooty_list = blob_support_aggregator.rooty_blob_fingerprints(k_root_support_threshold);
  const auto rooty_fingerprints = absl::flat_hash_set<Blob_fingerprint>(rooty_list.begin(), rooty_list.end());
  for (const auto& blob : index_order_traversal(blob_tree)) {
    const auto fingerprint = blob_tree.at(blob).fingerprint;
    view.at(blob).support = blob_support_aggregator.posterior_support_of(fingerprint);
    view.at(blob).is_rooty = rooty_fingerprints.contains(fingerprint);
  }
  for (const auto& blob : summary_blob_tree.pseudoroot_blobs) {
    view.at(blob).is_in_mst = true;
  }
}

// Refresh the views that the blob tree panels show from the current posterior tree.  If `new_posterior_sample`, the
// current tree is a new posterior tree (a new MCC snapshot) to be added to the posterior supports.
static auto refresh_blob_views(bool new_posterior_sample) -> void {
  if (not show_blob_tree) { return; }

  const auto& tree = ui_run->tree();
  const auto blob_tree = derive_blob_tree(tree);
  assert_tree_integrity(blob_tree);

  blob_view = make_blob_view(tree, blob_tree, blob_watermarks);

  if (new_posterior_sample) {
    accumulate_blob_tree(tree, blob_tree);
  }

  // The current blob tree donates the topology.  (There is nothing to summarize before the first posterior tree is
  // aggregated.)
  if (blob_support_aggregator.num_blob_trees > 0) {
    const auto summary_blob_tree = derive_summary_blob_tree(
        blob_support_aggregator, blob_tree, k_posterior_support_threshold, k_root_support_threshold);
    assert_tree_integrity(summary_blob_tree);
    mark_blob_view_posterior(blob_view, blob_tree, summary_blob_tree);
    summary_blob_view = make_summary_blob_view(tree, blob_tree, summary_blob_tree, summary_blob_watermarks);
  } else {
    summary_blob_view = Blob_view{};
  }
}

// Horizontal position of a blob in a panel
static auto blob_x(const Blob_view_node& blob, const Blob_depth_watermarks& watermarks) -> double {
  if (blob_x_axis == Blob_x_axis::time) {
    return x_for(blob.t_lo);
  } else {
    // Depths from the low to the high watermark are equally spaced, with room for one more column at the right
    return 0.05 + 0.90 * (blob.depth - watermarks.low) / (watermarks.high - watermarks.low + 1);
  }
}

static auto render_blob_view(const Blob_view& view, const Blob_depth_watermarks& watermarks) -> void {
  if (std::ssize(view) == 0) { return; }

  // Axis (only meaningful if x is time)
  color_3d(0.0, 0.0, 0.0);  // black lines
  if (blob_x_axis == Blob_x_axis::time) {
    draw_line(x_for(t_min_scale_bar), 0.03,
              x_for(t_max_scale_bar), 0.03);
  }

  // Blobs with low support (and the lines above and below them) are faded, except for the blobs of the MST and the
  // rooty blobs, which are highlighted instead (see below): the donor's root blob usually has low support, but is
  // still the most important blob to see.
  auto is_faded = [&](const Blob_view_node& node) {
    return node.support < k_posterior_support_threshold && not node.is_in_mst && not node.is_rooty;
  };
  auto is_mst_line = [&](const Blob_view_node& node, const Blob_view_node& parent_node) {
    return node.is_in_mst && parent_node.is_in_mst;
  };

  // Straight lines from each blob to its parent: ordinary lines first, then the lines of the MST on top of them, drawn
  // thick
  for (const auto mst_pass : {false, true}) {
    for (const auto& blob : index_order_traversal(view)) {
      if (blob == view.root) { continue; }

      const auto& node = view.at(blob);
      const auto& parent_node = view.at(node.parent);
      if (is_mst_line(node, parent_node) != mst_pass) { continue; }

      if (mst_pass) {
        color_3d(0.0, 0.0, 0.0);
      } else if (is_faded(node) || is_faded(parent_node)) {
        color_3d(0.85, 0.85, 0.85);
      } else {
        color_3d(0.0, 0.0, 0.0);
      }
      (mst_pass ? draw_thick_line : draw_line)(
          blob_x(parent_node, watermarks), parent_node.y, blob_x(node, watermarks), node.y);
    }
  }

  // Blobs are filled circles of the same size (shrinking only if leaf blobs are so crowded that they'd overlap),
  // with colors derived from their fingerprints (blended towards white if faded).  Blobs in the MST have a black ring
  // around them, and rooty blobs a bigger one, with a white gap.
  auto leaf_spacing_in_px = blob_leaf_spacing(view) * std::abs(dy);
  auto radius_in_px = std::clamp(0.45 * leaf_spacing_in_px, 1.5, 4.0);
  for (const auto& blob : index_order_traversal(view)) {
    const auto& node = view.at(blob);
    const auto x = blob_x(node, watermarks);
    const auto radius = node.is_pseudoroot ? 1.8 * radius_in_px : radius_in_px;
    if (node.is_rooty) {
      color_3d(0.0, 0.0, 0.0);
      fill_circle(x, node.y, radius + 3.0);
      color_3d(1.0, 1.0, 1.0);
      fill_circle(x, node.y, radius + 1.5);
    } else if (node.is_in_mst) {
      color_3d(0.0, 0.0, 0.0);
      fill_circle(x, node.y, radius + 1.5);
    }
    constexpr auto k_fade = 0.25;  // Fraction of the color that is kept when faded
    auto channel = [&](double c) { return is_faded(node) ? 1.0 - k_fade * (1.0 - c) : c; };
    color_3d(channel(node.color[0]), channel(node.color[1]), channel(node.color[2]));
    fill_circle(x, node.y, radius);
  }
}

static auto render_all() -> void {
  color_3d(1.0, 1.0, 1.0); // white background
  SDL_RenderClear(sdl_renderer);

  // Text
  color_3d(0.0, 0.0, 0.0);
  draw_text(absl::StrFormat("Step: %d", ui_run->step()).c_str(), 10, 10);
  draw_text(absl::StrFormat("Muts: %d", ui_run->num_muts()).c_str(), 10, 25);
  if (show_blob_tree) {
    draw_text(absl::StrFormat("Blobs: %d", std::ssize(blob_view)).c_str(), 10, 40);
    draw_text(absl::StrFormat("Summary blobs: %d (from %d trees)",
                              std::ssize(summary_blob_view),
                              blob_support_aggregator.num_blob_trees).c_str(), 10, 55);
    if (std::ssize(summary_blob_view) > 0) {
      draw_text(absl::StrFormat("Pseudoroot: %d blobs (root support %.1f%%)",
                                summary_blob_view.num_pseudoroot_blobs,
                                100.0 * summary_blob_view.pseudoroot_support).c_str(), 10, 70);
    }
  }

  // Define coordinates so (0,0) is bottom-left and (1,1) is top-right
  if (SDL_GetRendererOutputSize(sdl_renderer, &sdl_w, &sdl_h) != 0) {
    std::cerr << "Failed to get renderer output size\n";
    std::exit(EXIT_FAILURE);
  }

  // Coordinate system: (0,0) is bottom left, (1,1) is top-right
  ox = 0.0;
  oy = sdl_h;
  dx = sdl_w;
  dy = -sdl_h;

  // Panels, left to right: live tree (with the population curve overlaid), MCC tree and (optionally) blob tree and
  // summary blob tree
  auto num_panels = show_blob_tree ? 4 : 2;
  auto next_panel = 0;
  {
    auto panel = Panel_scope{next_panel++, num_panels};
    render_tree();
    render_pop_curve();
  }
  {
    auto panel = Panel_scope{next_panel++, num_panels};
    render_mcc();
  }
  if (show_blob_tree) {
    {
      auto panel = Panel_scope{next_panel++, num_panels};
      render_blob_view(blob_view, blob_watermarks);
    }
    {
      auto panel = Panel_scope{next_panel++, num_panels};
      render_blob_view(summary_blob_view, summary_blob_watermarks);
    }
  }

  SDL_RenderPresent(sdl_renderer);
}

static auto print_stats_line() -> void {
  using enum Real_seq_letter;

  const auto& tree = ui_run->tree();

  auto M_ts = [&M_ab = ui_run->num_muts_ab()]() {
    return M_ab[A][G] + M_ab[G][A] + M_ab[C][T] + M_ab[T][C];
  }();

  auto sum_nu = 0.0;
  auto sum_nu2 = 0.0;
  for (const auto& nu : ui_run->nu()) {
    sum_nu += nu;
    sum_nu2 += nu * nu;
  }
  auto mean_nu = sum_nu / tree.num_sites();
  auto mean_nu2 = sum_nu2 / tree.num_sites();
  auto sigma_nu = std::sqrt(mean_nu2 - mean_nu*mean_nu);

  auto steps_per_s = 0.0;
  if (timestamps.size() > 1) {
    const auto& earliest_timestamp = timestamps.front();
    const auto& latest_timestamp = timestamps.back();
    steps_per_s = static_cast<double>(latest_timestamp.step - earliest_timestamp.step)
        / (1e-9 * static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(
            latest_timestamp.time - earliest_timestamp.time).count()));
  }

  auto state_frequencies_at_root = ui_run->state_frequencies_of_ref_sequence();
  for (const auto& m : tree.at_root().mutations) {
    --state_frequencies_at_root[m.from];
    ++state_frequencies_at_root[m.to];
  }
  for (const auto& [mi_site, mi_from] : tree.at_root().missations.slow_elements(tree.ref_sequence)) {
    --state_frequencies_at_root[mi_from];
  }

  std::cerr << absl::StreamFormat("Step %12d, ", ui_run->step())
            << absl::StreamFormat("%.1f M steps/s, ", steps_per_s / 1e6)
            << absl::StreamFormat("%2d trees in MCC, ", tree_snapshots.size())
            << absl::StreamFormat("%4d blobs, ", show_blob_tree ? std::ssize(blob_view) : 0)
            << absl::StreamFormat("%4d summary blobs, ", show_blob_tree ? std::ssize(summary_blob_view) : 0)
      //<< absl::StreamFormat("%2d trees in iMCC, ",
      //                           incremental_mcc_tree == nullptr ? 0 : incremental_mcc_tree->num_trees())
            << absl::StreamFormat("%7d steps/refresh, ", steps_per_refresh)
            << absl::StreamFormat("num_muts = %d, ", ui_run->num_muts())
            << absl::StreamFormat("T = %.3g, ", calc_T(tree))
            << absl::StreamFormat("t_MRCA = %s, ", to_iso_date(tree.at_root().t))
            << absl::StreamFormat("log(posterior) = %.3g, ", ui_run->log_posterior())
            << absl::StreamFormat("log(G) = %.3g, ", ui_run->log_G())
            << absl::StreamFormat("log_coal = %.3g, ", ui_run->log_coalescent_prior())
            << absl::StreamFormat("log_other_priors = %.3g, ", ui_run->log_other_priors());
  const auto& pop_model = ui_run->pop_model();
  if (typeid(pop_model) == typeid(Exp_pop_model)) {
    const auto& exp_pop_model = static_cast<const Exp_pop_model&>(ui_run->pop_model());
    std::cerr << absl::StreamFormat("n0 = %.4g yr, ", exp_pop_model.pop_at_t0() / 365.0)
              << absl::StreamFormat("g = %.4g e-fold/yr, ", exp_pop_model.growth_rate() * 365.0)
              << absl::StreamFormat("min_pop = %.4g yr, ", exp_pop_model.min_pop() / 365.0);
  } else if (typeid(pop_model) == typeid(Skygrid_pop_model)) {
    const auto& skygrid_pop_model = static_cast<const Skygrid_pop_model&>(ui_run->pop_model());
    std::cerr << absl::StreamFormat("tau = %.4g, ", ui_run->skygrid_tau());
    auto log_365 = std::log(365.0);
    std::cerr << absl::StreamFormat("gamma_k (log yr) = %s---[", to_iso_date(skygrid_pop_model.x_lo()));
    for (auto k = 0; k != skygrid_pop_model.M(); ++k) {
      if (k != 0) { std::cerr << ", "; }
      std::cerr << absl::StreamFormat("%.4g", skygrid_pop_model.gamma(k) - log_365);
    }
    std::cerr << absl::StreamFormat("]---%s, ", to_iso_date(skygrid_pop_model.x_hi()));
    std::cerr << absl::StreamFormat("N_bar = %.4g yr, ", skygrid_pop_model.N_bar() / 365.0);
  }
  if (not ui_run->mpox_hack_enabled()) {
    std::cerr << absl::StreamFormat("mu = %.2g * 10^-3 subst / site / year, ", ui_run->mu() * 365 * 1000)
              << absl::StreamFormat("M_ts = %d, M_tv = %d, ", M_ts, ui_run->num_muts() - M_ts)
              << absl::StreamFormat("kappa = %.3g, ", ui_run->hky_kappa())
              << absl::StreamFormat("pi = [%.2g, %.2g, %.2g, %.2g], ",
                                    ui_run->hky_pi()[A],
                                    ui_run->hky_pi()[C],
                                    ui_run->hky_pi()[G],
                                    ui_run->hky_pi()[T]);
  } else {
    std::cerr << absl::StreamFormat("mpox_mu = %.2g * 10^-6 subst / site / year, ", ui_run->mpox_mu()*365*1e6)
              << absl::StreamFormat("mpox_mu* = %.2g * 10^-4 subst / site / year, ", ui_run->mpox_mu_star()*365*1e4);

    auto M_apobec = 0;
    for (const auto& node : index_order_traversal(tree)) {
      if (node == tree.root) { continue; }
      for (const auto& m : tree.at(node).mutations) {
        if (ui_run->evo().partition_for_site[m.site] == 1) {
          if ((m.from == Real_seq_letter::C && m.to == Real_seq_letter::T) ||
              (m.from == Real_seq_letter::G && m.to == Real_seq_letter::A)) {
            ++M_apobec;
          }
        }
      }
    }

    std::cerr << absl::StreamFormat("M_apobec = %d of %d, ", M_apobec, ui_run->num_muts());
  }

  std::cerr << (ui_run->alpha_move_enabled()
                ? absl::StreamFormat("alpha = %.3g, ", ui_run->alpha())
                : absl::StreamFormat("alpha OFF, "))
            << (ui_run->alpha_move_enabled()
                ? absl::StreamFormat("nu ~ %.3g +/- %.3g, ", mean_nu, sigma_nu)
                : absl::StreamFormat("nu = 1.000, "))
            << absl::StreamFormat("Root Seq counts: [%d, %d, %d, %d], ",
                                  state_frequencies_at_root[A],
                                  state_frequencies_at_root[C],
                                  state_frequencies_at_root[G],
                                  state_frequencies_at_root[T])
            << absl::StreamFormat("num_muts_ab counts: [%d, %d, %d, %d, %d, %d, %d, %d, %d, %d, %d, %d], ",
                                  ui_run->num_muts_ab()[A][C],
                                  ui_run->num_muts_ab()[A][G],
                                  ui_run->num_muts_ab()[A][T],
                                  ui_run->num_muts_ab()[C][A],
                                  ui_run->num_muts_ab()[C][G],
                                  ui_run->num_muts_ab()[C][T],
                                  ui_run->num_muts_ab()[G][A],
                                  ui_run->num_muts_ab()[G][C],
                                  ui_run->num_muts_ab()[G][T],
                                  ui_run->num_muts_ab()[T][A],
                                  ui_run->num_muts_ab()[T][C],
                                  ui_run->num_muts_ab()[T][G])
            << "\n";
}

//auto reset_imcc() -> void {
//  incremental_mcc_tree = std::make_unique<Incremental_mcc_tree>(max_tree_snapshots, 5, ui_run->tree().size(), ui_run->prng());
//}

// The MCC tree and the posterior supports of blobs are built from the same posterior trees (the snapshots), so they
// are reset together
static auto clear_tree_snapshots() -> void {
  tree_snapshots.clear();
  mcc_tree = {};
  reset_blob_posterior();
  summary_blob_view = Blob_view{};
}

// Accumulate the posterior supports and mean start times of blobs from scratch from the current snapshots, e.g., to
// catch up on the snapshots taken while the summary blob tree panel was hidden
static auto rebuild_blob_support_aggregator() -> void {
  reset_blob_posterior();
  for (const auto& snapshot : tree_snapshots) {
    accumulate_blob_tree(*snapshot, derive_blob_tree(*snapshot));
  }
}

static auto idle_func() -> void {

  if (steps_per_refresh <= 0) {
    std::this_thread::sleep_for(std::chrono::milliseconds(10));
    return;
  }

  auto step_granularity = steps_per_refresh;
  if (ui_log_output) {
    step_granularity = std::gcd(step_granularity, cmd->log_every);
  }
  if (ui_trees_output) {
    step_granularity = std::gcd(step_granularity, cmd->tree_every);
  }
  auto target_step = ((ui_run->step()/steps_per_refresh)+1)*steps_per_refresh;

  while (ui_run->step() < target_step) {
    auto steps_to_next_grain = ((ui_run->step()/step_granularity)+1)*step_granularity - ui_run->step();
    ui_run->do_mcmc_steps(steps_to_next_grain);

    if (ui_log_output) {
      auto log_now = (ui_run->step() % cmd->log_every) == 0;
      if (log_now) {
        ui_log_output->output_log(*ui_run);
        ui_log_output->flush();
      }
    }

    if (ui_trees_output) {
      auto tree_now = (ui_run->step() % cmd->tree_every) == 0;
      if (tree_now) {
        ui_trees_output->output_tree(*ui_run);
        ui_trees_output->flush();
      }
    }
  }

  timestamps.push_back(Timestamp{ui_run->step(), std::chrono::high_resolution_clock::now()});
  if (timestamps.size() > k_max_timestamps) {
    timestamps.pop_front();
  }

  tree_snapshots.push_back(std::make_shared<Phylo_tree>(ui_run->tree()));
  while (tree_snapshots.size() > max_tree_snapshots) {
    tree_snapshots.pop_front();
  }
  //incremental_mcc_tree->add_base_tree(ui_run->tree());

  static auto i = 0;
  if (++i % mcc_refresh_freq == 0) {
    trees_in_mcc.assign(begin(tree_snapshots), end(tree_snapshots));  // Destroys any dangling snapshots
    auto trees_in_mcc_ptrs = std::vector<Phylo_tree*>{};
    for (const auto& tree_in_mcc : trees_in_mcc) {
      trees_in_mcc_ptrs.push_back(tree_in_mcc.get());  // Removed std::shared_ptr wrapping
    }
    mcc_tree = derive_mcc_tree(std::move(trees_in_mcc_ptrs), ui_run->bitgen());
    //mcc_tree = incremental_mcc_tree->derive_mcc_tree();
  }

  refresh_blob_views(true);  // Before printing stats, which include the number of blobs.  The snapshot is a new posterior tree

  ui_dirty = true;  // The MCMC has moved on, so the picture is stale

  print_stats_line();
}

auto randomize_tree_times(Phylo_tree& tree) -> void {
  for (const auto& node : post_order_traversal(tree)) {  // Reset child times before parents
    if (tree.at(node).is_inner_node()) {
      auto earliest_child_t = std::min(tree.at(tree.at(node).left_child()).t, tree.at(tree.at(node).right_child()).t);
      tree.at(node).t = earliest_child_t - absl::Uniform(absl::IntervalOpenClosed, ui_run->bitgen(), 0.0, 10.0);
    }
  }

  randomize_mutation_times(tree, ui_run->bitgen());
}

auto start_log_output() -> void {
  if (ui_log_output == nullptr) {
    auto os_ptr = std::make_unique<std::ofstream>(cmd->log_filename.value_or("output.log"));
    ui_log_output = new Beasty_log_output{os_ptr.get(), cmd->beast_version, true};
    os_ptr.release();
    ui_log_output->output_headers(*ui_run);
  }
}

auto stop_log_output() -> void {
  if (ui_log_output != nullptr) {
    ui_log_output->output_footers(*ui_run);
    ui_log_output->flush();
    delete ui_log_output;
    ui_log_output = nullptr;
  }
}

auto start_trees_output() -> void {
  if (ui_trees_output == nullptr) {
    auto os_ptr = std::make_unique<std::ofstream>(cmd->trees_filename.value_or("output.trees"));
    ui_trees_output = new Beasty_trees_output{os_ptr.get(), cmd->beast_version, true};
    os_ptr.release();
    ui_trees_output->output_headers(*ui_run);
  }
}

auto stop_trees_output() -> void {
  if (ui_trees_output != nullptr) {
    ui_trees_output->output_footers(*ui_run);
    ui_trees_output->flush();
    delete ui_trees_output;
    ui_trees_output = nullptr;
  }
}

auto keyboard_func(char key) -> void {
  ui_dirty = true;  // Almost every key changes something on screen, and a spurious redraw is cheap

  switch (key) {
    case 's':
    case 'S': {
      t_min_x_axis = std::numeric_limits<double>::max();
      t_max_x_axis = -std::numeric_limits<double>::max();
      rescale_axes();
      blob_watermarks = Blob_depth_watermarks{};
      summary_blob_watermarks = Blob_depth_watermarks{};
      refresh_blob_views(false);  // Restarts the watermarks of blob depths from the current blob trees
      std::cerr << "*** AXES RESCALED ***" << std::endl;
      break;
    }
    case 'l':
    case 'L': {
      ladderize_tree = not ladderize_tree;
      if (ladderize_tree) {
        std::cerr << "*** TREE LADDERIZED FOR DISPLAY ***" << std::endl;
      } else {
        std::cerr << "*** TREE ROTATED TO MAXIMIZE OVERLAP WITH INPUT TIP ORDER ***" << std::endl;
      }
      break;
    }
    case 'r': {
      randomize_tree(ui_run->tree(), ui_run->bitgen());
      ui_run->tree_modified();
      std::cerr << "*** TREE RANDOMIZED ***" << std::endl;
      ui_run->set_alpha(1.0);  // Force reset of site relative rates, which may be so low as to cause underflows
      clear_tree_snapshots();
      //reset_imcc();
      refresh_blob_views(false);
      break;
    }
    case 't': {
      randomize_tree_times(ui_run->tree());
      ui_run->tree_modified();
      std::cerr << "*** TREE TIMES RANDOMIZED ***" << std::endl;
      refresh_blob_views(false);
      break;
    }
    case 'K':
    case 'k': {
      const auto& pop_model = ui_run->pop_model();
      if (typeid(pop_model) == typeid(Skygrid_pop_model)) {
        const auto& skygrid_pop_model = static_cast<const Skygrid_pop_model&>(ui_run->pop_model());
        auto M = skygrid_pop_model.M();
        auto new_avg_gamma = absl::Uniform(absl::IntervalOpenClosed, ui_run->bitgen(), -20.0, 20.0);
        auto new_gamma_k = std::vector<double>(M+1, new_avg_gamma);
        if (key == 'K') {
          for (auto k = 0; k <= M; ++k) {
            new_gamma_k[k] = new_avg_gamma + absl::Uniform(absl::IntervalOpenClosed, ui_run->bitgen(), -5.0, 5.0);
          }
          std::cerr << "*** SKYGRID POPULATION CURVE RANDOMIZED ***" << std::endl;
        } else {
          std::cerr << "*** SKYGRID POPULATION CURVE RESET TO RANDOM-CONSTANT ***" << std::endl;
        }
        ui_run->set_pop_model(std::make_shared<Skygrid_pop_model>(skygrid_pop_model.x(), new_gamma_k, skygrid_pop_model.type()));
      } else {
        std::cerr << "*** (ignoring request to randomize Skygrid population curve; not using Skygrid) ***" << std::endl;
      }
      break;
    }
    case 'T':
    case 'B': {
      if (key == 'B') {
        ui_run->set_only_displacing_inner_nodes(not ui_run->only_displacing_inner_nodes());
      } else if (key == 'T') {
        ui_run->set_topology_moves_enabled(not ui_run->topology_moves_enabled());
      }
      if (ui_run->only_displacing_inner_nodes()) {
        std::cerr << "*** ONLY INNER NODE DISPLACEMENT MOVES ENABLED ***" << std::endl;
      } else if (not ui_run->topology_moves_enabled()) {
        std::cerr << "*** ONLY TOPOLOGY-PRESERVING MOVES ENABLED ***" << std::endl;
      } else {
        std::cerr << "*** ALL MCMC MOVES ENABLED ***" << std::endl;
      }
      break;
    }
    case 'C': {
      ui_run->set_repartitioning_enabled(not ui_run->repartitioning_enabled());
      if (ui_run->repartitioning_enabled()) {
        std::cerr << "*** REPARTITIONING ENABLED ***" << std::endl;
      } else {
        std::cerr << "*** REPARTITIONING DISABLED ***" << std::endl;
      }
      break;
    }
    case 'A': {
      if (ui_run->alpha_move_enabled()) {
        ui_run->set_alpha_move_enabled(false);
        ui_run->set_alpha(10.0);
        std::cerr << "*** SITE RATE HETEROGENEITY OFF ***" << std::endl;
      } else {
        ui_run->set_alpha_move_enabled(true);
        std::cerr << "*** SITE RATE HETEROGENEITY ON ***" << std::endl;
      }
      break;
    }
    case 'a': {
      ui_run->set_alpha(10.0);
      std::cerr << "*** ALPHA RESET TO 10.0, ALL SITE RELATIVE RATES (nu) RESET TO 1.0 ***" << std::endl;
      break;
    }
    case 'U': {
      if (ui_run->mu_move_enabled()) {
        ui_run->set_mu_move_enabled(false);
        std::cerr << "*** MUTATION RATE FIXED ***" << std::endl;
      } else {
        ui_run->set_mu_move_enabled(true);
        std::cerr << "*** MUTATION RATE WILL BE INFERRED ***" << std::endl;
      }
      break;
    }
    case 'u': {
      ui_run->set_mu(1.0e-3 / 365.0);
      std::cerr << "*** MU RESET TO 1.0x10^-3 / site / year ***" << std::endl;
      break;
    }
    case 'Z': {
      if (ui_run->final_pop_size_move_enabled()) {
        ui_run->set_final_pop_size_move_enabled(false);
        std::cerr << "*** FINAL POPULATION SIZE FIXED ***" << std::endl;
      } else {
        ui_run->set_final_pop_size_move_enabled(true);
        std::cerr << "*** FINAL POPULATION SIZE WILL BE INFERRED ***" << std::endl;
      }
      break;
    }
    case 'z': {
      const auto& pop_model = ui_run->pop_model();
      if (typeid(pop_model) == typeid(Exp_pop_model)) {
        const auto& exp_pop_model = static_cast<const Exp_pop_model&>(pop_model);
        ui_run->set_pop_model(std::make_shared<Exp_pop_model>(exp_pop_model.t0(), 3.0 * 365.0, exp_pop_model.growth_rate(), exp_pop_model.min_pop()));
        std::cerr << "*** FINAL POPULATION SIZE RESET TO 3.0 years ***" << std::endl;
      } else {
        std::cerr << "*** POP MODEL IS OF TYPE " << typeid(pop_model).name() << ", IGNORING COMMAND TO RESET FINAL POPULATION SIZE ***" << std::endl;
      }
      break;
    }
    case 'G': {
      if (ui_run->pop_growth_rate_move_enabled()) {
        ui_run->set_pop_growth_rate_move_enabled(false);
        std::cerr << "*** POPULATION GROWTH RATE FIXED ***" << std::endl;
      } else {
        ui_run->set_pop_growth_rate_move_enabled(true);
        std::cerr << "*** POPULATION GROWTH RATE WILL BE INFERRED ***" << std::endl;
      }
      break;
    }
    case 'g': {
      const auto& pop_model = ui_run->pop_model();
      if (typeid(pop_model) == typeid(Exp_pop_model)) {
        const auto& exp_pop_model = static_cast<const Exp_pop_model&>(pop_model);
        ui_run->set_pop_model(std::make_shared<Exp_pop_model>(exp_pop_model.t0(), exp_pop_model.pop_at_t0(), 0.0, exp_pop_model.min_pop()));
        std::cerr << "*** POPULATION GROWTH RATE RESET TO 0.0 e-foldings / year ***" << std::endl;
      } else {
        std::cerr << "*** POP MODEL IS OF TYPE " << typeid(pop_model).name() << ", IGNORING COMMAND TO RESET POPULATION GROWTH RATE ***" << std::endl;
      }
      break;
    }
    case '=':
    case '+':  // Shift-=
    case '-':
    case '0': {
      switch (key) {
        case '=': steps_per_refresh = (steps_per_refresh < 1) ? 1 : steps_per_refresh * 10; break;
        case '+': steps_per_refresh = 100'000; break;
        case '-': steps_per_refresh = std::max(int64_t{0}, steps_per_refresh / 10); break;
        case '0': steps_per_refresh = 0; break;
      }
      std::cerr << "*** " << steps_per_refresh << " steps per refresh ***" << std::endl;
      if (steps_per_refresh > 0) {
         clear_tree_snapshots();
         //reset_imcc();
      }
      break;
    }
    case '!': {  // Shift-1
      std::cerr << "*** SINGLE STEP ***" << std::endl;
      steps_per_refresh = 1;
      idle_func();
      steps_per_refresh = 0;
      return;  // idle_func has already refreshed the display and printed a stats line
    }
    case 'q': {
      sdl_running = false;
      return;
    }
    case '1':
    case '2':
    case '3':
    case '4':
    case '5':
    case '6':
    case '7':
    case '8':
    case '9': {
      auto new_num_parts = 1 << static_cast<int>(key - '1');
      ui_run->set_num_parts(new_num_parts);
      std::cerr << "*** USING " << ui_run->num_parts() << " SUBTREES IN PARALLEL ***" << std::endl;
      timestamps.clear();
      break;
    }
    case 'm':
    case 'M': {
      if (key == 'm' && max_tree_snapshots > 1) {
        max_tree_snapshots /= 2;
      } else if (key == 'M') {
        max_tree_snapshots *= 2;
      }
      std::cerr << "*** USING UP TO " << max_tree_snapshots << " TREES TO BUILD MCC ***" << std::endl;
      //reset_imcc();
      break;
    }
    case 'p':
    case 'P': {
      if (mcc_nodes_are_mrcas) {
        mcc_nodes_are_mrcas = false;
        std::cerr << "*** MCC NODES ARE DEFINED TRADITIONALLY ***" << std::endl;
      } else {
        mcc_nodes_are_mrcas = true;
        std::cerr << "*** MCC NODES ARE MRCAS ***" << std::endl;
      }
      break;
    }
    case 'n':
    case 'N': {
      if (key == 'n' && mcc_refresh_freq > 1) {
        mcc_refresh_freq /= 2;
      } else if (key == 'N') {
        mcc_refresh_freq *= 2;
      }
      std::cerr << "*** RECALCUlATING MCC EVERY " << mcc_refresh_freq << " TREES ***" << std::endl;
      break;
    }
    default: {
      return;  // Avoid redisplay and stats line
    }
    case 'i':
    case 'I': {
      std::cerr << "*** EXPORTING ANALOGOUS BEAST INPUT FILE FOR BEAST VERSION " << cmd->beast_version << " ('beast.xml') ***" << std::endl;
      auto os = std::ofstream("beast2.xml");
      if (os) {
        export_beast_input(*ui_run, cmd->beast_version, os);
      }
      std::cerr << "*** EXPORT COMPLETE ***" << std::endl;
      break;
    }
    case 'o':
    case 'O': {
      if (ui_log_output == nullptr && ui_trees_output == nullptr) {
        start_log_output();
        start_trees_output();
        std::cerr << "*** BEAST-COMPATIBLE OUTPUT (version " << cmd->beast_version << ") ENABLED ***" << std::endl;
      } else {
        stop_log_output();
        stop_trees_output();
        std::cerr << "*** BEAST-COMPATIBLE OUTPUT DISABLED ***" << std::endl;
      }
      break;
    }
    case 'h':
    case 'H': {
      std::cerr << "*** EXPORTING RESOLVED FASTA ('snapshot.fasta') ***" << std::endl;
      auto os = std::ofstream("snapshot.fasta");
      if (os) {
        output_resolved_fasta(ui_run->tree(), os);
      }
      std::cerr << "*** EXPORT COMPLETE ***" << std::endl;
      break;
    };
    case 'f': {  // In honor of Frank Liu, who did most of the POPLAR work that preceded the blob tree panel
      show_blob_tree = not show_blob_tree;
      if (show_blob_tree) {
        rebuild_blob_support_aggregator();  // Catch up with the snapshots taken while the panels were hidden
        refresh_blob_views(false);
        std::cerr << "*** BLOB TREE AND SUMMARY BLOB TREE PANELS SHOWN ***" << std::endl;
      } else {
        std::cerr << "*** BLOB TREE AND SUMMARY BLOB TREE PANELS HIDDEN ***" << std::endl;
      }
      break;
    }
    case 'F': {
      blob_x_axis = (blob_x_axis == Blob_x_axis::time) ? Blob_x_axis::depth : Blob_x_axis::time;
      if (blob_x_axis == Blob_x_axis::time) {
        std::cerr << "*** BLOB TREE X AXIS IS NOW TIME ***" << std::endl;
      } else {
        std::cerr << "*** BLOB TREE X AXIS IS NOW DEPTH ***" << std::endl;
      }
      break;
    }
    case 'x':
    case 'X': {
      ui_run->set_mpox_hack_enabled(not ui_run->mpox_hack_enabled());
      if (ui_run->mpox_hack_enabled()) {
        std::cerr << "*** MPOX HACK ENABLED ***" << std::endl;
      } else {
        std::cerr << "*** MPOX HACK DISABLED ***" << std::endl;
      }
      break;
    }
  }
  print_stats_line();
}

auto ui_init([[maybe_unused]] int *argc, [[maybe_unused]] char **argv) -> void {
  if (SDL_Init(SDL_INIT_EVERYTHING) != 0) {
    std::cerr << absl::StreamFormat("error initializing SDL: %s\n", SDL_GetError());
    std::exit(EXIT_FAILURE);
  }
  
  sdl_window = SDL_CreateWindow("Delphy", // creates a window
                                SDL_WINDOWPOS_CENTERED,
                                SDL_WINDOWPOS_CENTERED,
                                1800, 1800,
                                SDL_WINDOW_RESIZABLE | SDL_WINDOW_ALLOW_HIGHDPI);
  // PV: Note from docs for mac:
  // "On Apple's macOS, you must set the NSHighResolutionCapable Info.plist property to YES, otherwise you will not receive a High-DPI OpenGL canvas."
  if (sdl_window == nullptr) {
    std::cerr << absl::StreamFormat("error creating SDL window: %s\n", SDL_GetError());
    std::exit(EXIT_FAILURE);
  }
  
  sdl_renderer = SDL_CreateRenderer(sdl_window, -1, SDL_RENDERER_ACCELERATED);
  
  if (TTF_Init() != 0) {
    std::cerr << absl::StreamFormat("error initializing SDL_ttf: %s\n", TTF_GetError());
    std::exit(EXIT_FAILURE);
  }

  for (auto maybe_font_path : {
      "/Library/Fonts/Arial.ttf",  // FIXME: Not sure about this path?
      "/usr/share/fonts/truetype/freefont/FreeSans.ttf"}) {
    ttf_font = TTF_OpenFont(maybe_font_path, 24);
    if (ttf_font != nullptr) {
      break;
    }
  }
  if (ttf_font == nullptr) {
    std::cerr << absl::StreamFormat("WARNING, could not load any font, will not draw text on screen: %s\n",
                                    TTF_GetError());
  }
}

auto ui_finalize() -> void {
  if (ttf_font != nullptr) {
    TTF_CloseFont(ttf_font);
  }
  TTF_Quit();
  SDL_DestroyRenderer(sdl_renderer);
  SDL_DestroyWindow(sdl_window);
  SDL_Quit();
}

auto ui_sdl_loop() -> void {
  sdl_running = true;
  while (sdl_running) {
    auto e = SDL_Event{};
    while (SDL_PollEvent(&e) != 0) {
      switch (e.type) {
        
        case SDL_QUIT:
          return;
          
        case SDL_TEXTINPUT:
          keyboard_func(e.text.text[0]);
          break;

        case SDL_WINDOWEVENT:
          // Without continuous rendering, the window needs to be redrawn whenever its contents are invalidated
          switch (e.window.event) {
            case SDL_WINDOWEVENT_SIZE_CHANGED:
            case SDL_WINDOWEVENT_EXPOSED:
            case SDL_WINDOWEVENT_RESTORED:
            case SDL_WINDOWEVENT_SHOWN:
              ui_dirty = true;
              break;
          }
          break;

      }
    }

    if (ui_dirty) {
      ui_dirty = false;
      render_all();
    }
    idle_func();
  }
}

auto ui_main_loop(Processed_cmd_line& c) -> int {
  cmd = &c;
  ui_run = c.run.get();

  //reset_imcc();

  if (cmd->log_filename.has_value()) {
    start_log_output();
  }
  if (cmd->trees_filename.has_value()) {
    start_trees_output();
  }

  // Set up leaf_index Node_vector
  leaf_index.assign(std::ssize(ui_run->tree()), 0);
  auto next_leaf_index = Node_index{0};
  const auto& tree = ui_run->tree();
  for (const auto& node : index_order_traversal(tree)) {  // index-order => leaf indices match input order in FASTA/MAPLE
    if (tree.at(node).is_tip()) {
      leaf_index[node] = next_leaf_index;
      ++next_leaf_index;
    }
  }

  refresh_blob_views(false);  // Populate the blob tree panels before the first frame

  print_stats_line();

  // Main SDL event loop
  ui_sdl_loop();

  stop_log_output();
  stop_trees_output();

  ui_run = nullptr;

  return 1;
}

}  // namespace delphy

auto main(int argc, char** argv) -> int {
  using namespace delphy;

  absl::InitializeLog();
  ui_init(&argc, argv);

  auto scope = Local_arena_scope{};

  auto c = process_args(argc, argv);

  return ui_main_loop(c);
}
