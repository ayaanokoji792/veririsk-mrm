#include "veririsk/csv.hpp"

#include <charconv>
#include <cmath>
#include <fstream>
#include <iterator>

#include "veririsk/dates.hpp"

namespace veririsk {

void append_double(std::string& out, double x) {
    if (!std::isfinite(x)) throw std::runtime_error("a NaN or infinity reached the output");
    if (x == 0.0) {  // also turns -0.0 into 0.0
        out += "0.0";
        return;
    }
    char buf[40];
    const auto r = std::to_chars(buf, buf + sizeof buf, x, std::chars_format::scientific);
    std::string_view s(buf, static_cast<std::size_t>(r.ptr - buf));
    if (s.front() == '-') {
        out += '-';
        s.remove_prefix(1);
    }
    const std::size_t e = s.find('e');
    std::string digits(1, s[0]);
    if (e > 2) digits += s.substr(2, e - 2);
    int exp10 = 0;
    const std::size_t first = s[e + 1] == '+' ? e + 2 : e + 1;
    std::from_chars(s.data() + first, s.data() + s.size(), exp10);

    const int nd = static_cast<int>(digits.size());
    if (exp10 < -4 || exp10 >= 16) {
        out += digits[0];
        if (nd > 1) {
            out += '.';
            out.append(digits, 1);
        }
        out += exp10 < 0 ? "e-" : "e+";
        const int a = std::abs(exp10);
        if (a < 10) out += '0';
        out += std::to_string(a);
    } else if (exp10 < 0) {
        out += "0.";
        out.append(static_cast<std::size_t>(-exp10 - 1), '0');
        out += digits;
    } else if (nd <= exp10 + 1) {
        out += digits;
        out.append(static_cast<std::size_t>(exp10 + 1 - nd), '0');
        out += ".0";
    } else {
        const auto whole = static_cast<std::size_t>(exp10 + 1);
        out.append(digits, 0, whole);
        out += '.';
        out.append(digits, whole);
    }
}

CsvWriter::CsvWriter(std::string_view header) : buf_(header) {
    for (const char c : header) columns_ += c == ',';
    buf_ += '\n';
}
void CsvWriter::sep() {
    if (in_row_++ > 0) buf_ += ',';
}
CsvWriter& CsvWriter::field(std::string_view s) {
    sep();
    buf_ += s;
    return *this;
}
CsvWriter& CsvWriter::field(double x) {
    sep();
    append_double(buf_, x);
    return *this;
}
CsvWriter& CsvWriter::field(std::int64_t x) {
    sep();
    buf_ += std::to_string(x);
    return *this;
}
CsvWriter& CsvWriter::empty() {
    sep();
    return *this;
}
void CsvWriter::end_row() {
    if (in_row_ != columns_) throw std::logic_error("CSV row has the wrong number of fields");
    buf_ += '\n';
    in_row_ = 0;
}
void CsvWriter::save(const std::filesystem::path& path) const {
    if (path.has_parent_path()) std::filesystem::create_directories(path.parent_path());
    std::filesystem::path tmp = path;
    tmp += ".tmp";
    {
        std::ofstream f(tmp, std::ios::binary);
        f.write(buf_.data(), static_cast<std::streamsize>(buf_.size()));
        f.close();
        if (!f) throw std::runtime_error("cannot write " + tmp.string());
    }
    std::filesystem::rename(tmp, path);
}

std::string read_file(const std::filesystem::path& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw InputError("cannot open " + path.string());
    return {std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>()};
}

namespace {
std::string compact(double x) {
    char b[32];
    const auto r = std::to_chars(b, b + sizeof b, x);
    return {b, r.ptr};
}

std::string expected_header(const MarketStatics& ms) {
    std::string h = "date";
    for (const double t : ms.ois_t) h += ",ois:" + compact(t);
    for (std::size_t r = 0; r < kRatings; ++r)
        for (const double t : ms.cr_t) h += ",cr:" + std::string(kRatingNames[r]) + ":" + compact(t);
    for (const auto& n : ms.eq_name) h += ",eq:" + n;
    for (std::size_t u = 0; u < kEq; ++u)
        for (const double t : ms.vol_t[u])
            for (const double k : ms.vol_k[u])
                h += ",iv:" + ms.eq_name[u] + ":" + compact(t) + ":" + compact(k);
    return h;
}
}  // namespace

History read_history(const std::filesystem::path& path, const MarketStatics& ms) {
    const std::string text = read_file(path);
    const auto fail = [&](std::size_t line, const std::string& what) {
        return InputError(path.string() + ":" + std::to_string(line) + ": " + what);
    };
    const std::size_t eol = text.find('\n');
    if (eol == std::string::npos || std::string_view(text).substr(0, eol) != expected_header(ms))
        throw fail(1, "header does not name the 129 factors in contract order");

    History h;
    std::vector<double> rows;  // row-major while reading, because the row count is unknown
    std::size_t line = 1;
    int previous = -1000000;
    for (const char *p = text.data() + eol + 1, *end = text.data() + text.size(); p < end;) {
        ++line;
        if (end - p < 11) throw fail(line, "short row");
        h.dates.emplace_back(p, 10);
        const int day = parse_date(h.dates.back());
        if (day <= previous) throw fail(line, "dates must increase");
        previous = day;
        p += 10;
        for (int f = 0; f < kFactors; ++f) {
            if (p >= end || *p != ',') throw fail(line, "expected 129 values");
            double x = 0;
            const auto r = std::from_chars(p + 1, end, x);
            if (r.ec != std::errc() || !std::isfinite(x)) throw fail(line, "not a number");
            if (f >= kOis && x <= 0) throw fail(line, "spreads, spots and vols must be positive");
            rows.push_back(x);
            p = r.ptr;
        }
        if (p >= end || *p != '\n') throw fail(line, "expected the end of the row");
        ++p;
    }
    h.rows = h.dates.size();
    h.data.resize(rows.size());
    for (std::size_t d = 0; d < h.rows; ++d)
        for (std::size_t f = 0; f < kFactors; ++f) h.data[f * h.rows + d] = rows[d * kFactors + f];
    return h;
}

/// Name of each factor, in column order, for buckets.csv.
std::vector<std::string> factor_names(const MarketStatics& ms) {
    const std::string h = expected_header(ms);
    std::vector<std::string> out;
    for (std::size_t i = h.find(',') + 1; i != 0;) {
        const std::size_t j = h.find(',', i);
        out.push_back(h.substr(i, j == std::string::npos ? j : j - i));
        i = j + 1;
    }
    return out;
}

}  // namespace veririsk
