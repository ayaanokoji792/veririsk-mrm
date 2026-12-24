#include "veririsk/commands.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "veririsk/batch.hpp"
#include "veririsk/contract.hpp"
#include "veririsk/credit.hpp"
#include "veririsk/csv.hpp"
#include "veririsk/greeks.hpp"
#include "veririsk/importance.hpp"
#include "veririsk/normal.hpp"
#include "veririsk/pricers.hpp"
#include "veririsk/quantile.hpp"
#include "veririsk/scenario.hpp"
#include "veririsk/study.hpp"

namespace veririsk {
namespace {

std::string_view name(Book b) { return kBookNames[static_cast<std::size_t>(b)]; }

const std::filesystem::path& history_named(const Options& o, std::string_view want) {
    for (const auto& h : o.histories)
        if (h.first == want) return h.second;
    throw InputError("--history is missing" + (want == "main" ? "" : " " + std::string(want)));
}
History main_history(const Options& o, const Inputs& in) {
    History h = read_history(history_named(o, "main"), in.market.statics);
    check_history_ends_today(h, in.market);
    return h;
}

double tail_probability(const Config& c) { return static_cast<double>(10000 - c.credit.alpha_bp) / 10000.0; }


/// The first eleven columns that credit.csv and convergence.csv share.
void simulation_fields(CsvWriter& w, const std::string& measure, bool t, const std::string& scenario, bool is,
                       std::int64_t n, int replication, const TailStats& s) {
    w.field(measure).field(t ? "student_t4" : "gaussian").field(scenario).field(is ? "is" : "naive");
    w.field(n).field(replication).field(s.var).field(s.se).field(s.lo).field(s.hi).field(s.es);
}

}  // namespace

Inputs load_inputs(const Options& o) {
    Inputs in;
    in.config = load_config(o.config);
    in.market = load_market(o.market);
    in.portfolio = load_portfolio(o.portfolio, in.market.statics);
    return in;
}

void run_price(const Options& o, const Inputs& in) {
    const MarketStatics& ms = in.market.statics;
    const Portfolio& pf = in.portfolio;
    const StateView state(in.market.state);
    const GreekBumps& b = in.config.greeks;

    CsvWriter w(
        "id,type,book,pv,a_delta,a_gamma,a_vega,a_dv01,a_cs01,b_delta,b_gamma,b_vega,b_dv01,b_cs01,"
        "r_delta,r_gamma,r_vega,r_dv01,r_cs01");
    for (const Position& p : pf.positions) {
        w.field(p.id).field(kPosTypeNames[static_cast<std::size_t>(p.type)]).field(name(p.book));
        w.field(price(ms, pf, p, state));
        for (const Greeks& g : {analytic_greeks(ms, pf, p, state), bumped_greeks(ms, pf, p, state, b),
                                factor_greeks(ms, pf, p, state, b)})
            w.field(g.delta).field(g.gamma).field(g.vega).field(g.dv01).field(g.cs01);
        w.end_row();
    }
    w.save(o.out / "positions.csv");

    const BatchPricer pricer(ms, pf, BatchPricer::all(pf));
    const Sensitivities s = sensitivities(pricer, state, b, false);
    const std::vector<std::string> factor = factor_names(ms);
    CsvWriter bw("id,factor,sens");
    for (std::size_t i = 0; i < pf.positions.size(); ++i)
        for (int f = 0; f < kFactors; ++f)
            if (std::abs(s.at(i, f)) >= 1e-6) {
                bw.field(pf.positions[i].id).field(factor[static_cast<std::size_t>(f)]).field(s.at(i, f));
                bw.end_row();
            }
    bw.save(o.out / "buckets.csv");

    CsvWriter lw("book,grid,x,y,pnl");
    for (const LadderRow& r : ladder(in.market, pf, in.config)) {
        lw.field(name(r.book)).field(r.spot_vol ? "spot_vol" : "rate_spread").field(r.x).field(r.y).field(r.pnl);
        lw.end_row();
    }
    lw.save(o.out / "ladder.csv");
}

void run_market(const Options& o, const Inputs& in) {
    const History h = main_history(o, in);
    CsvWriter sw("book,horizon,scenario,date_from,date_to,pnl,pnl_ir,pnl_cr,pnl_eq,pnl_vol");
    CsvWriter mw("book,horizon,measure,alpha_bp,value,ci_lo,ci_hi");
    for (const int horizon : in.config.horizons) {
        const auto rows = historical_scenarios(in.market.statics, in.portfolio, h, in.market.state, horizon,
                                               in.config.window);
        for (const Book book : {Book::Trading, Book::Banking}) {
            std::vector<double> loss;
            std::int64_t j = 0;
            for (const ScenarioRow& r : rows[static_cast<std::size_t>(book)]) {
                sw.field(name(book)).field(horizon).field(++j).field(h.dates[r.from]).field(h.dates[r.to]);
                sw.field(r.pnl);
                for (const double x : r.alone) sw.field(x);
                sw.end_row();
                loss.push_back(-r.pnl);
            }
            std::sort(loss.begin(), loss.end());
            for (const int a : {std::min(in.config.var_alpha_bp, in.config.es_alpha_bp),
                                std::max(in.config.var_alpha_bp, in.config.es_alpha_bp)}) {
                double lo = 0, hi = 0;
                hist_var_interval(loss, a, lo, hi);
                mw.field(name(book)).field(horizon).field("VaR").field(a).field(hist_var(loss, a)).field(lo).field(hi);
                mw.end_row();
                mw.field(name(book)).field(horizon).field("ES").field(a).field(hist_es(loss, a)).empty().empty();
                mw.end_row();
            }
        }
    }
    sw.save(o.out / "scenarios.csv");
    mw.save(o.out / "market_risk.csv");
}

void run_backtest(const Options& o, const Inputs& in) {
    CsvWriter w("history,date,next_date,var_" + std::to_string(in.config.var_alpha_bp) + ",var_" +
                std::to_string(in.config.es_alpha_bp) + ",es_" + std::to_string(in.config.es_alpha_bp) + ",pnl");
    for (const char* which : {"main", "null"}) {
        const History h = which == std::string_view("main")
                              ? main_history(o, in)
                              : read_history(history_named(o, which), in.market.statics);
        for (const BacktestRow& r : backtest(in.market.statics, in.portfolio, h, in.config)) {
            w.field(which).field(h.dates[r.day]).field(h.dates[r.day + 1]);
            w.field(r.var).field(r.var_low).field(r.es).field(r.pnl);
            w.end_row();
        }
    }
    w.save(o.out / "backtest.csv");
}

void run_explain(const Options& o, const Inputs& in) {
    const History h = main_history(o, in);
    CsvWriter w("book,date,next_date,pnl,alone_ir,alone_cr,alone_eq,alone_vol,expl_ir,expl_cr,expl_eq,expl_vol,"
                "cross,residual");
    for (const ExplainRow& r : explain(in.market.statics, in.portfolio, h, in.config)) {
        w.field("trading").field(h.dates[r.day]).field(h.dates[r.day + 1]).field(r.pnl);
        for (const double x : r.alone) w.field(x);
        for (const double x : r.explained) w.field(x);
        w.field(r.cross).field(r.residual);
        w.end_row();
    }
    w.save(o.out / "explain.csv");
}

void run_stress(const Options& o, const Inputs& in) {
    CsvWriter w("scenario,id,pv_base,pv_stress");
    for (const StressScenario& s : load_stress(o.stress, in.market.statics)) {
        const StressValues v = stress_values(in.market, in.portfolio, s);
        for (std::size_t i = 0; i < in.portfolio.positions.size(); ++i) {
            w.field(s.id).field(in.portfolio.positions[i].id).field(v.base[i]).field(v.stressed[i]);
            w.end_row();
        }
    }
    w.save(o.out / "stress_positions.csv");
}

void run_credit(const Options& o, const Inputs& in) {
    const CreditConfig& cc = in.config.credit;
    const double tau = tail_probability(in.config);
    const std::string bp = std::to_string(cc.alpha_bp);
    const std::vector<StressScenario> stresses = load_stress(o.stress, in.market.statics);

    CsvWriter w("measure,copula,scenario,method,n,replication,var_" + bp + ",se,ci_lo,ci_hi,es_" + bp +
                ",el,capital,mean_loss,mean_se");
    CsvWriter contrib("measure,issuer,es_" + bp);
    CsvWriter hist("measure,bin_lo,bin_hi,count");
    CsvWriter pilots("measure,x,mu_1,mu_2,mu_3,mu_4,mu_5,mu_6");

    for (const CreditMeasure* measure : {&cc.ec, &cc.irc}) {
        const bool deduct = measure == &cc.ec;
        const auto row = [&](bool t, const std::string& scenario, bool is, const CreditModel& model, const Paths& p) {
            const TailStats s = tail_stats(p.loss, p.weight, tau);
            const MeanStats mean = mean_loss(p);
            const double el = t ? mean.mean : model.expected_loss();
            simulation_fields(w, measure->name, t, scenario, is, static_cast<std::int64_t>(p.loss.size()), 0, s);
            w.field(el).field(deduct ? s.var - el : std::max(s.var, 0.0)).field(mean.mean).field(mean.se);
            w.end_row();
            return s;
        };
        const StreamKey key = StreamKey::of(in.config.seed, measure->stream);
        const StreamKey pilot_key = StreamKey::of(in.config.seed, measure->pilot_stream);
        CreditRun plain;
        plain.key = key;

        const CreditModel gaussian(build_obligors(in.market, in.portfolio, *measure, nullptr),
                                   build_copula(in.market, in.config, *measure, nullptr, false));
        {
            const Paths p = simulate(gaussian, plain, 0, cc.n_naive);
            row(false, "base", false, gaussian, p);
            constexpr int kBins = 65;
            std::array<std::int64_t, kBins> count{};
            for (const double x : p.loss) {
                const double bin = std::floor((x + 10e6) / 2e6);
                if (bin >= 0 && bin < kBins) ++count[static_cast<std::size_t>(bin)];
            }
            for (int i = 0; i < kBins; ++i) {
                hist.field(measure->name).field(-10e6 + 2e6 * i).field(-10e6 + 2e6 * (i + 1));
                hist.field(count[static_cast<std::size_t>(i)]);
                hist.end_row();
            }
        }
        {
            const CreditModel t(build_obligors(in.market, in.portfolio, *measure, nullptr),
                                build_copula(in.market, in.config, *measure, nullptr, true));
            row(true, "base", false, t, simulate(t, plain, 0, cc.n_naive));
        }
        {
            const Pilot pilot = run_pilot(gaussian, pilot_key, cc.n_pilot, tau, cc.defensive);
            const CreditRun run = importance_run(gaussian, key, pilot, cc.defensive);
            const Paths p = simulate(gaussian, run, 0, cc.n_is);
            const TailStats s = row(false, "base", true, gaussian, p);
            pilots.field(measure->name).field(pilot.x);
            for (const double x : pilot.mu) pilots.field(x);
            pilots.end_row();
            const std::vector<double> share = issuer_contributions(gaussian, run, p, s.var, s.es);
            for (int i = 0; i < gaussian.size(); ++i) {
                contrib.field(measure->name);
                contrib.field(in.portfolio.issuers[static_cast<std::size_t>(gaussian.source(i))].id);
                contrib.field(share[static_cast<std::size_t>(i)]);
                contrib.end_row();
            }
        }
        for (const StressScenario& s : stresses) {
            const CreditModel model(build_obligors(in.market, in.portfolio, *measure, &s),
                                    build_copula(in.market, in.config, *measure, &s, false));
            const Pilot pilot = run_pilot(model, pilot_key, cc.n_pilot, tau, cc.defensive);
            row(false, s.id, true, model,
                simulate(model, importance_run(model, key, pilot, cc.defensive), 0, cc.n_is));
        }
    }
    w.save(o.out / "credit.csv");
    contrib.save(o.out / "credit_contrib.csv");
    hist.save(o.out / "credit_hist.csv");
    pilots.save(o.out / "pilot.csv");
}

void run_converge(const Options& o, const Inputs& in) {
    const CreditConfig& cc = in.config.credit;
    const double tau = tail_probability(in.config);
    const std::string bp = std::to_string(cc.alpha_bp);
    CsvWriter w("measure,copula,scenario,method,n,replication,var_" + bp + ",se,ci_lo,ci_hi,es_" + bp);
    const auto reps = static_cast<std::size_t>(in.config.conv_replications);
    for (const CreditMeasure* measure : {&cc.ec, &cc.irc}) {
        const CreditModel model(build_obligors(in.market, in.portfolio, *measure, nullptr),
                                build_copula(in.market, in.config, *measure, nullptr, false));
        const Pilot pilot = run_pilot(model, StreamKey::of(in.config.seed, measure->pilot_stream), cc.n_pilot, tau,
                                      cc.defensive);
        for (const bool is : {true, false}) {
            CreditRun run = is ? importance_run(model, {}, pilot, cc.defensive) : CreditRun{};
            std::vector<std::vector<TailStats>> stats(in.config.conv_n.size(), std::vector<TailStats>(reps));
            for (std::size_t r = 0; r < reps; ++r) {
                run.key = StreamKey::of(in.config.seed, measure->stream, static_cast<int>(r) + 1);
                const Paths p = simulate(model, run, 0, in.config.conv_n.back());
                const std::span<const double> loss(p.loss), weight(p.weight);
                for (std::size_t i = 0; i < in.config.conv_n.size(); ++i) {
                    const auto n = static_cast<std::size_t>(in.config.conv_n[i]);
                    stats[i][r] = tail_stats(loss.first(n), is ? weight.first(n) : weight, tau);
                }
            }
            for (std::size_t i = 0; i < in.config.conv_n.size(); ++i)
                for (std::size_t r = 0; r < reps; ++r) {
                    simulation_fields(w, measure->name, false, "base", is, in.config.conv_n[i],
                                      static_cast<int>(r) + 1, stats[i][r]);
                    w.end_row();
                }
        }
    }
    w.save(o.out / "convergence.csv");
}

void run_bench(const Options& o, const Inputs& in) {
    const CreditConfig& cc = in.config.credit;
    const double tau = tail_probability(in.config);
    CsvWriter w("obligors,n,var_" + std::to_string(cc.alpha_bp) + ",se,ci_lo,ci_hi,limit,gap");
    constexpr std::int64_t kPaths = 16384;
    for (const int n : {75, 300, 1200}) {
        const CreditModel model(benchmark_obligors(in.market, n), benchmark_copula(in.market));
        const Pilot pilot = run_pilot(model, StreamKey::of(in.config.seed, 7), kPaths, tau, cc.defensive);
        const Paths p =
            simulate(model, importance_run(model, StreamKey::of(in.config.seed, 6), pilot, cc.defensive), 0, kPaths);
        const TailStats s = tail_stats(p.loss, p.weight, tau);
        std::array<double, kSectors> psi{};
        psi[0] = norm_inv(tau);
        const double limit = model.conditional_loss(psi);
        w.field(n).field(kPaths).field(s.var).field(s.se).field(s.lo).field(s.hi).field(limit);
        w.field(s.var / limit - 1.0);
        w.end_row();
    }
    w.save(o.out / "benchmark.csv");
}

void run_variance(const Options& o, const Inputs& in) {
    CsvWriter w("measure,statistic,method,n,replications,mean,sd,reported_se,se_ratio,variance_ratio,ratio_lo,"
                "ratio_hi,us_per_path,efficiency");
    for (const StudyRow& r : variance_study(in.market, in.portfolio, in.config, o.paths, o.replications)) {
        w.field(r.measure).field(r.statistic).field(r.method).field(r.n).field(r.replications).field(r.mean).field(r.sd);
        r.reported_se > 0 ? w.field(r.reported_se) : w.empty();
        w.field(r.se_ratio).field(r.variance_ratio).field(r.ratio_lo).field(r.ratio_hi);
        w.field(r.us_per_path).field(r.efficiency);
        w.end_row();
        std::printf("%-4s %-10s %-14s sd %12.0f   SE ratio %6.3f   variance / %8.2f   at equal time / %8.2f\n",
                    r.measure.c_str(), r.statistic.c_str(), r.method.c_str(), r.sd, r.se_ratio, r.variance_ratio,
                    r.efficiency);
    }
    w.save(o.out / "variance_reduction.csv");
}

}  // namespace veririsk
