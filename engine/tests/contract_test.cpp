// The border: what the engine must refuse, and the exact text it must write.
#include <bit>
#include <limits>
#include <random>
#include <unistd.h>

#include "check.hpp"
#include "fixture.hpp"
#include "veririsk/commands.hpp"
#include "veririsk/json.hpp"

using namespace veririsk;

namespace {

const std::filesystem::path& scratch() {
    struct Folder {
        std::filesystem::path path =
            std::filesystem::temp_directory_path() / ("veririsk_contract_" + std::to_string(::getpid()));
        Folder() { std::filesystem::create_directories(path); }
        ~Folder() {
            std::error_code ignored;
            std::filesystem::remove_all(path, ignored);
        }
    };
    static const Folder folder;
    return folder.path;
}
std::filesystem::path write(const std::string& name, const std::string& text) {
    std::ofstream(scratch() / name, std::ios::binary) << text;
    return scratch() / name;
}
/// Replaces the first `from` after the first `anchor`.
std::string edit(std::string text, const std::string& anchor, const std::string& from, const std::string& to) {
    const std::size_t a = text.find(anchor);
    const std::size_t i = a == std::string::npos ? a : text.find(from, a);
    if (i == std::string::npos) throw std::logic_error("the edit does not apply: " + anchor + " / " + from);
    return text.replace(i, from.size(), to);
}
int run(const std::string& file, const std::filesystem::path& changed, const std::string& command = "price") {
    const auto pick = [&](const char* f) { return (file == f ? changed : fixture::data / f).string(); };
    std::vector<std::string> args{command, "--config", pick("config.json"), "--market", pick("market.json"),
                                  "--portfolio", pick("portfolio.json"), "--out", (scratch() / "out").string()};
    if (command == "stress") args.insert(args.end(), {"--stress", pick("stress.json")});
    if (command == "market") args.insert(args.end(), {"--history", pick("history.csv")});
    return run_main(args);
}

std::string text_of(double x) {
    std::string s;
    append_double(s, x);
    return s;
}

}  // namespace

TEST("broken inputs end with exit code 2") {
    struct Break {
        const char *file, *anchor, *from, *to;
    };
    const Break breaks[] = {
        {"config.json", "\"seed\"", "20261224", "-1"},
        {"config.json", "\"seed\"", "20261224", "1.5"},
        {"config.json", "\"run_id\"", "\"run_id\"", "\"surprise\": 1, \"run_id\""},
        {"config.json", "\"n_is\"", "131072", "131073"},
        {"config.json", "veririsk.config/1", "veririsk.config/1", "veririsk.config/2"},
        {"config.json", "\"window\"", "500", "\"500\""},
        {"market.json", "\"credit\"", "0.00188899", "0.00018889"},        // rule 1: s T falls
        {"market.json", "\"AA\"", "0.0016674", "0.0011"},                 // rule 1: AA inside AAA
        {"market.json", "\"sigma\"", "0.305153", "0.2"},                  // rule 2: calendar
        {"market.json", "\"sigma\"", "0.291153", "0.36"},                 // rule 2: butterfly
        {"market.json", "\"sector_corr\"", "0.55", "0.56"},               // rule 3: not symmetric
        {"market.json", "\"p_1y\"", "0.906844046302", "0.906844046402"},  // rule 4: row sum
        {"market.json", "\"asof\"", "2026-06-30", "2026-06-31"},
        {"market.json", "\"asof\"", "\"asof\"", "\"as_of\""},
        {"portfolio.json", "BND002", "BND002", "BND001"},                 // rule 5: duplicate id
        {"portfolio.json", "BND001", "ISS01", "ISS99"},                   // rule 5: unknown issuer
        {"portfolio.json", "BND001", "2038-09-01", "2026-06-30"},         // rule 5: matured
        {"portfolio.json", "CDS001", "ISS09", "ISS32"},                   // rule 6
        {"portfolio.json", "IRS007", "2027-03-30", "2027-04-30"},         // rule 7: start
        {"portfolio.json", "IRS007", "\"float_accrued\": 1.0", "\"float_accrued\": 1.1"},
        {"portfolio.json", "BND001", "60000000", "0"},
        {"portfolio.json", "OPT001", "AXL", "ZZZ"},
        {"stress.json", "\"class_corr\"", "0.2", "0.21"},
    };
    std::puts("      (the \"bad input\" messages below are expected)");
    for (const Break& b : breaks) {
        const auto path = write(b.file, edit(read_file(fixture::data / b.file), b.anchor, b.from, b.to));
        const int code = run(b.file, path, std::string(b.file) == "stress.json" ? "stress" : "price");
        check::report(code == 2, b.file, 0, std::string("accepted a broken input: ") + b.anchor + " -> " + b.to);
    }
    // Rule 8, and damaged history files.
    const std::string history = read_file(fixture::data / "history.csv");
    CHECK(run("history.csv", write("history.csv", edit(history, "\n2026-06-30", "0.03442595", "0.03442596")), "market") == 2);
    CHECK(run("history.csv", write("history.csv", edit(history, "\n2026-06-29", ",", ",x")), "market") == 2);
    CHECK(run("history.csv", write("history.csv", edit(history, "date", "ois:0.25", "ois:0.3")), "market") == 2);
    CHECK(run("history.csv", scratch() / "absent.csv", "market") == 2);
    CHECK(run("", "") == 0);
    CHECK(run_main({"nonsense"}) == 2);
    CHECK(run_main({"price"}) == 2);
    CHECK(run_main({}) == 2);
    CHECK(run_main({"selftest", "--vectors", write("v.json", edit(read_file(fixture::golden / "vectors.json"), "norm_inv",
                                                                  "-3.090232306167813", "-3.090232306168813")).string()}) == 1);
}

TEST("JSON: accepts the standard, refuses the rest") {
    const auto parse = [](const char* s) { return Json::parse(s, "t"); };
    CHECK(parse(" {\"a\": [1, -2.5e3, true, null, \"x\\u00e9\\n\"]} ")["a"].array(5)[1].number() == -2500);
    CHECK(parse("\"\\u00e9\"").string() == "\xC3\xA9");
    for (const char* bad : {"", "{", "[1,]", "{\"a\":1,}", "01", "+1", ".5", "1.", "1e", "NaN", "1e999", "[1] 2",
                            "{\"a\":1,\"a\":2}", "'a'", "\"\\x\"", "\"unterminated", "\"\\ud800\"", "[1 2]", "tru"})
        THROWS(InputError, parse(bad));
    THROWS(InputError, Json::parse(std::string(100000, '['), "t"));  // depth runs out, not the stack
}

TEST("numbers are written as Python's repr writes them") {
    const std::pair<double, const char*> cases[] = {
        {0.0, "0.0"}, {-0.0, "0.0"}, {1.0, "1.0"}, {-30.0, "-30.0"}, {0.1, "0.1"}, {1e-4, "0.0001"},
        {1e-5, "1e-05"}, {1.5e-7, "1.5e-07"}, {1e15, "1000000000000000.0"}, {1e16, "1e+16"},
        {1.2345e22, "1.2345e+22"}, {1e100, "1e+100"}, {120000000.0, "120000000.0"}, {123.456, "123.456"},
        {5e-324, "5e-324"}, {0.30000000000000004, "0.30000000000000004"}};
    for (const auto& [x, want] : cases) check::report(text_of(x) == want, __FILE__, __LINE__, text_of(x) + " is not " + want);
    THROWS(std::runtime_error, text_of(std::numeric_limits<double>::quiet_NaN()));
    THROWS(std::runtime_error, text_of(std::numeric_limits<double>::infinity()));
    std::mt19937_64 rng(6);
    for (int i = 0; i < 100000; ++i) {
        const double x = std::bit_cast<double>(rng());
        if (std::isfinite(x)) CHECK(std::strtod(text_of(x).c_str(), nullptr) == x);
    }
}

TEST("a row with the wrong number of fields cannot be written") {
    CsvWriter w("a,b");
    w.field(1);
    THROWS(std::logic_error, w.end_row());
}
