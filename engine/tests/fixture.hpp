// The frozen inputs, loaded once per test program.
#pragma once

#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "veririsk/contract.hpp"
#include "veririsk/csv.hpp"

#ifndef VERIRISK_CONTRACT_DIR
#error "define VERIRISK_CONTRACT_DIR as the repository root"
#endif

namespace fixture {

inline const std::filesystem::path root = VERIRISK_CONTRACT_DIR;
inline const std::filesystem::path data = root / "data/v1";
inline const std::filesystem::path golden = root / "docs/contract/golden";

struct Inputs {
    veririsk::Config config = veririsk::load_config(data / "config.json");
    veririsk::Market market = veririsk::load_market(data / "market.json");
    veririsk::Portfolio portfolio = veririsk::load_portfolio(data / "portfolio.json", market.statics);
};
inline const Inputs& inputs() {
    static const Inputs in;
    return in;
}

struct Table {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
    [[nodiscard]] std::size_t column(const std::string& name) const {
        for (std::size_t i = 0; i < header.size(); ++i)
            if (header[i] == name) return i;
        throw std::runtime_error("no column " + name);
    }
    [[nodiscard]] double number(std::size_t row, const std::string& name) const {
        return std::stod(rows[row][column(name)]);
    }
    [[nodiscard]] const std::string& text(std::size_t row, const std::string& name) const {
        return rows[row][column(name)];
    }
};
inline Table read_table(const std::filesystem::path& path) {
    std::istringstream in(veririsk::read_file(path));
    const auto split = [](const std::string& line) {
        std::vector<std::string> out(1);
        for (const char c : line) {
            if (c == ',') out.emplace_back();
            else out.back() += c;
        }
        return out;
    };
    Table t;
    std::string line;
    std::getline(in, line);
    t.header = split(line);
    while (std::getline(in, line)) t.rows.push_back(split(line));
    return t;
}

}  // namespace fixture
