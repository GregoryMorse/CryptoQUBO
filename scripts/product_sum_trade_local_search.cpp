// Fast candidate search for width-two product-sum trade colorings.
//
// This is deliberately a candidate generator, not a proof procedure.  Every
// reported coloring must still be checked by verify_trade_syndrome_coloring.

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

int main(int argc, char** argv) {
  if (argc < 2 || argc > 4) {
    std::cerr << "usage: product_sum_trade_local_search EDGES.u16 "
                 "[restarts] [steps]\n";
    return 2;
  }
  const int restarts = argc >= 3 ? std::stoi(argv[2]) : 100;
  const int steps = argc >= 4 ? std::stoi(argv[3]) : 1000000;
  std::ifstream input(argv[1], std::ios::binary | std::ios::ate);
  if (!input) {
    std::cerr << "cannot open edge file\n";
    return 2;
  }
  const std::streamsize bytes = input.tellg();
  if (bytes % (4 * sizeof(std::uint16_t)) != 0) {
    std::cerr << "edge file has the wrong size\n";
    return 2;
  }
  input.seekg(0);
  std::vector<std::array<std::uint16_t, 4>> edges(
      bytes / (4 * sizeof(std::uint16_t)));
  input.read(reinterpret_cast<char*>(edges.data()), bytes);
  if (!input) {
    std::cerr << "could not read edge file\n";
    return 2;
  }
  std::uint16_t maximum_row = 0;
  for (const auto& edge : edges) {
    for (auto row : edge) maximum_row = std::max(maximum_row, row);
  }
  std::vector<std::vector<int>> incidence(maximum_row + 1);
  for (int edge = 0; edge < static_cast<int>(edges.size()); ++edge) {
    for (auto row : edges[edge]) incidence[row].push_back(edge);
  }

  std::mt19937_64 random(0x8f31c54d7ULL);
  std::uniform_int_distribution<int> color_distribution(0, 3);
  std::uniform_int_distribution<int> delta_distribution(1, 3);
  int global_best = static_cast<int>(edges.size());
  std::vector<std::uint8_t> global_colors;

  for (int restart = 0; restart < restarts; ++restart) {
    std::vector<std::uint8_t> colors(maximum_row + 1);
    for (auto& color : colors) color = color_distribution(random);
    colors[0] = 0;  // Remove global color-translation symmetry.
    std::vector<std::uint8_t> syndrome(edges.size());
    std::vector<int> bad;
    std::vector<int> bad_position(edges.size(), -1);
    auto insert_bad = [&](int edge) {
      if (bad_position[edge] >= 0) return;
      bad_position[edge] = static_cast<int>(bad.size());
      bad.push_back(edge);
    };
    auto erase_bad = [&](int edge) {
      const int position = bad_position[edge];
      if (position < 0) return;
      const int moved = bad.back();
      bad[position] = moved;
      bad_position[moved] = position;
      bad.pop_back();
      bad_position[edge] = -1;
    };
    for (int edge = 0; edge < static_cast<int>(edges.size()); ++edge) {
      std::uint8_t value = 0;
      for (auto row : edges[edge]) value ^= colors[row];
      syndrome[edge] = value;
      if (value == 0) insert_bad(edge);
    }

    for (int step = 0; step < steps && !bad.empty(); ++step) {
      if (static_cast<int>(bad.size()) < global_best) {
        global_best = static_cast<int>(bad.size());
        global_colors = colors;
        std::cerr << "best " << global_best << " restart " << restart
                  << " step " << step << "\n";
      }
      const int selected_edge = bad[random() % bad.size()];
      int best_change = std::numeric_limits<int>::max();
      std::vector<std::pair<std::uint16_t, std::uint8_t>> best_moves;
      for (auto row : edges[selected_edge]) {
        if (row == 0) continue;
        for (std::uint8_t delta = 1; delta <= 3; ++delta) {
          int change = 0;
          for (int edge : incidence[row]) {
            change += ((syndrome[edge] ^ delta) == 0)
                      - (syndrome[edge] == 0);
          }
          if (change < best_change) {
            best_change = change;
            best_moves.clear();
          }
          if (change == best_change) best_moves.emplace_back(row, delta);
        }
      }
      std::uint16_t row;
      std::uint8_t delta;
      if ((random() % 1000) < 25) {
        do {
          row = edges[selected_edge][random() % 4];
        } while (row == 0);
        delta = delta_distribution(random);
      } else {
        const auto move = best_moves[random() % best_moves.size()];
        row = move.first;
        delta = move.second;
      }
      for (int edge : incidence[row]) {
        const bool was_bad = syndrome[edge] == 0;
        syndrome[edge] ^= delta;
        const bool is_bad = syndrome[edge] == 0;
        if (was_bad && !is_bad) erase_bad(edge);
        if (!was_bad && is_bad) insert_bad(edge);
      }
      colors[row] ^= delta;
    }
    if (bad.empty()) {
      std::cout << "SAT\n";
      for (std::size_t row = 0; row < colors.size(); ++row) {
        if (row) std::cout << ',';
        std::cout << static_cast<int>(colors[row]);
      }
      std::cout << "\n";
      return 0;
    }
  }
  std::cout << "UNKNOWN " << global_best << "\n";
  return 1;
}
