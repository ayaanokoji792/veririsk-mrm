// Latency and throughput of the hot paths, written as CSV.
//
//   veririsk_microbench --data DIR --out DIR [--milliseconds N]
//
//   latency.csv     one thread: p50, p95, p99 of single operations, and items per second
//   throughput.csv  whole workloads on 1, 2, 4, .. threads
//   machine.csv     what it ran on
//
// How a latency is measured. Each sample times `calls` back-to-back calls, chosen so that a sample
// lasts at least about 2 us; below that the clock itself (some 20-30 ns) would be a visible part of
// the result. The sample divided by `calls` is recorded. With calls > 1 a percentile is therefore of
// short averages, which hides jitter shorter than a sample; the column is there so nobody has to
// guess. Every operation is warmed up first, and results are folded into a sink so that none can be
// optimised away.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <deque>
#include <fstream>
#include <functional>
#include <string>
#include <thread>

#include "reference_credit.hpp"
#include "veririsk/batch.hpp"
#include "veririsk/contract.hpp"
#include "veririsk/credit.hpp"
#include "veririsk/csv.hpp"
#include "veririsk/greeks.hpp"
#include "veririsk/importance.hpp"
#include "veririsk/parallel.hpp"
#include "veririsk/pricers.hpp"
#include "veririsk/quantile.hpp"
#include "veririsk/scenario.hpp"

using namespace veririsk;
using Clock = std::chrono::steady_clock;

namespace {

volatile double g_sink = 0;

double seconds(Clock::duration d) { return std::chrono::duration<double>(d).count(); }

class Latency {
public:
    /// `op` does one call and returns a number that depends on the work. `items` says how many units
    /// (valuations, paths, ..) one call covers. Everything `op` refers to must outlive run_all().
    void add(std::string name, std::string isa, std::string unit, double items, std::function<double()> op) {
        ops_.push_back({std::move(name), std::move(isa), std::move(unit), items, std::move(op), 1, {}});
    }
    /// The operations take turns for several rounds. On a shared machine a slow spell then falls on
    /// all of them a little instead of on one of them entirely.
    void run_all(double budget_seconds) {
        constexpr int kRounds = 8;
        for (Op& o : ops_) {
            double sum = 0;
            for (;; o.calls *= 2) {
                const auto t0 = Clock::now();
                for (long i = 0; i < o.calls; ++i) sum += o.body();
                if (seconds(Clock::now() - t0) >= 2e-6 || o.calls >= (1L << 20)) break;
            }
            g_sink = g_sink + sum;
        }
        for (int round = 0; round < kRounds; ++round)
            for (Op& o : ops_) sample(o, budget_seconds / kRounds);
    }
    void save(const std::filesystem::path& path) {
        CsvWriter csv("operation,isa,unit,items_per_call,calls,samples,p50_ns,p95_ns,p99_ns,mean_ns,items_per_second");
        std::printf("%-30s %-9s %12s %12s %12s %16s\n", "operation", "isa", "p50 ns", "p95 ns", "p99 ns", "items / s");
        for (Op& o : ops_) {
            std::vector<double>& ns = o.ns;
            std::sort(ns.begin(), ns.end());
            const auto at = [&](double q) {  // nearest rank
                const auto r = static_cast<std::size_t>(std::ceil(q * static_cast<double>(ns.size())));
                return ns[std::max<std::size_t>(r, 1) - 1];
            };
            double mean = 0;
            for (const double x : ns) mean += x / static_cast<double>(ns.size());
            csv.field(o.name).field(o.isa).field(o.unit).field(o.items).field(static_cast<std::int64_t>(o.calls));
            csv.field(static_cast<std::int64_t>(ns.size())).field(at(0.5)).field(at(0.95)).field(at(0.99)).field(mean);
            csv.field(o.items * 1e9 / mean);
            csv.end_row();
            std::printf("%-30s %-9s %12.1f %12.1f %12.1f %16.0f\n", o.name.c_str(), o.isa.c_str(), at(0.5), at(0.95),
                        at(0.99), o.items * 1e9 / mean);
        }
        csv.save(path);
    }

private:
    struct Op {
        std::string name, isa, unit;
        double items;
        std::function<double()> body;
        long calls;
        std::vector<double> ns;
    };
    static void sample(Op& o, double budget) {
        double sum = 0;
        const auto warm = Clock::now();
        while (seconds(Clock::now() - warm) < 0.1 * budget) sum += o.body();
        const auto begin = Clock::now();
        const std::size_t before = o.ns.size();
        while ((seconds(Clock::now() - begin) < budget || o.ns.size() < before + 25) && o.ns.size() < before + 25000) {
            const auto t0 = Clock::now();
            for (long i = 0; i < o.calls; ++i) sum += o.body();
            o.ns.push_back(seconds(Clock::now() - t0) * 1e9 / static_cast<double>(o.calls));
        }
        g_sink = g_sink + sum;
    }
    std::vector<Op> ops_;
};

std::string cpu_name() {
    std::ifstream f("/proc/cpuinfo");
    for (std::string line; std::getline(f, line);)
        if (line.starts_with("model name")) return line.substr(line.find(':') + 2);
    return "unknown";
}

}  // namespace

int main(int argc, char** argv) {
    std::filesystem::path data, out;
    double budget = 0.4;
    for (int i = 1; i + 1 < argc; i += 2) {
        const std::string flag = argv[i];
        if (flag == "--data") data = argv[i + 1];
        else if (flag == "--out") out = argv[i + 1];
        else if (flag == "--milliseconds") budget = std::max(1.0, std::atof(argv[i + 1])) / 1000;
    }
    if (data.empty() || out.empty()) {
        std::fputs("usage: veririsk_microbench --data DIR --out DIR [--milliseconds N]\n", stderr);
        return 2;
    }
    try {
        const Config cfg = load_config(data / "config.json");
        const Market m = load_market(data / "market.json");
        const Portfolio pf = load_portfolio(data / "portfolio.json", m.statics);
        const History h = read_history(data / "history.csv", m.statics);
        const std::string best = kernels().name;
        std::vector<const Kernels*> isas;
        for (const char* name : {"baseline", "avx2", "avx512"})
            if (const Kernels* k = kernels_named(name)) isas.push_back(k);
        const auto by_id = [&](const char* id) -> const Position& {
            for (const Position& p : pf.positions)
                if (p.id == id) return p;
            throw InputError(std::string("no position ") + id);
        };
        Latency lat;

        // ---- one position, scalar
        for (const auto& [name, id] : {std::pair{"price_bond", "BND009"}, {"price_cds", "CDS002"},
                                       {"price_swap", "IRS006"}, {"price_option", "OPT005"}}) {
            const Position& p = by_id(id);
            lat.add(name, "scalar", "valuations", 1, [&m, &pf, &p] { return price(m.statics, pf, p, m.state); });
            lat.add(std::string(name) + "_greeks", "scalar", "valuations", 1,
                    [&m, &pf, &p] { return analytic_greeks(m.statics, pf, p, m.state).dv01; });
        }

        // ---- the book: the scalar pricers, then the flat-array kernel on eight markets
        const auto n = static_cast<double>(pf.positions.size());
        lat.add("book_1_market", "scalar", "valuations", n, [&] {
            double sum = 0;
            for (const Position& p : pf.positions) sum += price(m.statics, pf, p, m.state);
            return sum;
        });
        BatchPricer all(m.statics, pf, BatchPricer::all(pf));
        StateBlock block;
        const Shocks daily(h, 1);
        daily.apply(m.state, h.rows - 8, h.rows - 1, kAllClasses, block);
        std::vector<double> pv(pf.positions.size() * kLanes);
        for (const Kernels* k : isas) {
            lat.add("book_8_markets", k->name, "valuations", n * kLanes, [&, k] {
                all.use(*k);
                all.value(block, pv.data());
                return pv[0];
            });
        }

        // ---- historical simulation of the trading book
        const Shocks ten_day(h, 10);
        BatchPricer trading(m.statics, pf, BatchPricer::in_book(pf, Book::Trading));
        const auto nt = static_cast<double>(trading.size());
        const auto window = static_cast<std::size_t>(cfg.window);
        std::vector<double> loss(window);
        for (const Kernels* k : isas) {
            lat.add("var_es_500_scenarios", k->name, "valuations", nt * static_cast<double>(window), [&, k] {
                trading.use(*k);
                scenario_pnl(trading, ten_day, m.state, h.rows - window, window, loss.data());
                for (double& x : loss) x = -x;
                std::sort(loss.begin(), loss.end());
                return hist_var(loss, 9900) + hist_es(loss, 9750);
            });
        }
        lat.add("all_bucket_sensitivities", best, "sensitivities", n * kFactors, [&] {
            all.use(kernels());
            return sensitivities(all, m.state, cfg.greeks, false).first[0];
        });

        // ---- credit paths
        constexpr std::int64_t kPaths = 64;
        struct CreditCase {
            std::vector<ObligorSpec> obligors;
            CopulaSpec copula;
            CreditModel model;
            CreditRun run;
            reference::Settings plain;
            std::uint64_t next = 0;
            std::vector<double> loss, weight;
            CreditCase(std::vector<ObligorSpec> o, const CopulaSpec& c)
                : obligors(std::move(o)), copula(c), model(obligors, c), loss(kPaths), weight(kPaths) {}
        };
        std::deque<CreditCase> cases;
        for (const CreditMeasure* measure : {&cfg.credit.ec, &cfg.credit.irc})
            for (const bool is : {false, true}) {
                CreditCase& c = cases.emplace_back(build_obligors(m, pf, *measure, nullptr),
                                                   build_copula(m, cfg, *measure, nullptr, false));
                if (is) {
                    const Pilot pilot = run_pilot(c.model, StreamKey::of(cfg.seed, measure->pilot_stream),
                                                  cfg.credit.n_pilot, 0.001, cfg.credit.defensive);
                    c.run = importance_run(c.model, {}, pilot, cfg.credit.defensive);
                    c.plain.mu = pilot.mu;
                    c.plain.x = pilot.x;
                }
                c.run.key = c.plain.key = StreamKey::of(cfg.seed, measure->stream);
                c.plain.importance = is;
                c.plain.defensive = cfg.credit.defensive;
                const std::string name = std::string(measure == &cfg.credit.ec ? "ec" : "irc") + (is ? "_path_is" : "_path_naive");
                lat.add(name, "scalar", "paths", 1,
                        [&c] { return reference::simulate(c.obligors, c.copula, c.plain, c.next++ % 131072).loss; });
                for (const Kernels* k : isas)
                    lat.add(name + "_x64", k->name, "paths", kPaths, [&c, k] {
                        k->credit_paths(c.model.program(), c.run, c.next % 131072, kPaths, c.loss.data(), c.weight.data(),
                                        nullptr);
                        c.next = (c.next + kPaths) / kPaths * kPaths;
                        return c.loss[0];
                    });
            }

        std::vector<double> x(131072), w(131072, 0.002);
        std::uint64_t s = 1;
        for (double& v : x) {
            s = s * 6364136223846793005ULL + 1442695040888963407ULL;
            v = static_cast<double>(s >> 11);
        }
        lat.add("tail_quantile_131072", "scalar", "paths", 131072, [&] { return tail_stats(x, {}, 0.001).es; });
        lat.add("weighted_tail_131072", "scalar", "paths", 131072, [&] { return tail_stats(x, w, 0.001).es; });
        lat.run_all(budget);
        lat.save(out / "latency.csv");

        // ---- whole workloads by thread count
        CsvWriter tp("workload,isa,threads,unit,items,seconds,items_per_second,speedup");
        std::printf("\n%-30s %8s %12s %16s %9s\n", "workload", "threads", "seconds", "items / s", "speedup");
        std::vector<int> counts;
        const int hardware = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
        for (int t = 1; t < hardware; t *= 2) counts.push_back(t);
        counts.push_back(hardware);
        const CreditModel ec(build_obligors(m, pf, cfg.credit.ec, nullptr), build_copula(m, cfg, cfg.credit.ec, nullptr, false));
        const Pilot pilot = run_pilot(ec, StreamKey::of(cfg.seed, 3), cfg.credit.n_pilot, 0.001, cfg.credit.defensive);
        const CreditRun tilted = importance_run(ec, StreamKey::of(cfg.seed, 1), pilot, cfg.credit.defensive);
        CreditRun naive;
        naive.key = tilted.key;
        struct Workload {
            const char *name, *unit;
            double items;
            std::function<double()> body;
        };
        const Workload workloads[] = {
            {"backtest_1000_days", "valuations", nt * static_cast<double>(cfg.backtest_days) * (cfg.window + 3.0),
             [&] { return backtest(m.statics, pf, h, cfg)[0].var; }},
            {"ec_naive_524288_paths", "paths", static_cast<double>(cfg.credit.n_naive),
             [&] { return simulate(ec, naive, 0, cfg.credit.n_naive).loss[0]; }},
            {"ec_is_131072_paths", "paths", static_cast<double>(cfg.credit.n_is),
             [&] { return simulate(ec, tilted, 0, cfg.credit.n_is).loss[0]; }},
        };
        for (const Workload& work : workloads) {
            std::vector<double> fastest(counts.size(), 1e300);
            for (int round = 0; round < 12; ++round)  // thread counts take turns, as above
                for (std::size_t c = 0; c < counts.size(); ++c) {
                    set_threads(counts[c]);
                    const auto t0 = Clock::now();
                    g_sink = g_sink + work.body();
                    fastest[c] = std::min(fastest[c], seconds(Clock::now() - t0));
                }
            for (std::size_t c = 0; c < counts.size(); ++c) {
                tp.field(work.name).field(best).field(counts[c]).field(work.unit).field(work.items).field(fastest[c]);
                tp.field(work.items / fastest[c]).field(fastest[0] / fastest[c]);
                tp.end_row();
                std::printf("%-30s %8d %12.4f %16.0f %9.2f\n", work.name, counts[c], fastest[c], work.items / fastest[c],
                            fastest[0] / fastest[c]);
            }
        }
        set_threads(0);
        tp.save(out / "throughput.csv");

        CsvWriter mw("cpu,hardware_threads,isa,compiler");
        std::string cpu = cpu_name();
        std::replace(cpu.begin(), cpu.end(), ' ', '_');  // the contract's CSV has no spaces or quotes
        std::string compiler = VERIRISK_COMPILER;
        std::replace(compiler.begin(), compiler.end(), ' ', '_');
        mw.field(cpu).field(hardware).field(best).field(compiler);
        mw.end_row();
        mw.save(out / "machine.csv");
        std::printf("\n%s, %d threads, %s, %s\n", cpu.c_str(), hardware, best.c_str(), compiler.c_str());
    } catch (const std::exception& e) {
        std::fprintf(stderr, "veririsk_microbench: %s\n", e.what());
        return 3;
    }
    return 0;
}
