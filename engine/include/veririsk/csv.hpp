// CSV output under the contract's rules, and the reader for the history files.
#pragma once

#include <cstdint>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

#include "veririsk/types.hpp"

namespace veririsk {

/// Shortest text that reads back to the same double, laid out like Python's repr so that the two
/// languages write the same bytes. Throws on NaN and infinity.
void append_double(std::string& out, double x);

class CsvWriter {
public:
    explicit CsvWriter(std::string_view header);
    CsvWriter& field(std::string_view s);
    CsvWriter& field(double x);
    CsvWriter& field(std::int64_t x);
    CsvWriter& field(int x) { return field(static_cast<std::int64_t>(x)); }
    CsvWriter& empty();
    void end_row();
    [[nodiscard]] const std::string& text() const { return buf_; }
    /// Written to a temporary name and renamed, so a reader never sees half a file.
    void save(const std::filesystem::path& path) const;

private:
    void sep();
    std::string buf_;
    std::size_t columns_ = 1, in_row_ = 0;
};

History read_history(const std::filesystem::path& path, const MarketStatics& ms);
/// Name of each factor in column order, as in the history header.
std::vector<std::string> factor_names(const MarketStatics& ms);
std::string read_file(const std::filesystem::path& path);

}  // namespace veririsk
