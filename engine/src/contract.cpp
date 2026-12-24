#include "veririsk/contract.hpp"

#include <algorithm>
#include <cmath>
#include <set>

#include "veririsk/csv.hpp"
#include "veririsk/dates.hpp"
#include "veririsk/json.hpp"
#include "veririsk/linalg.hpp"
#include "veririsk/normal.hpp"

namespace veririsk {
namespace {

[[noreturn]] void bad(const Json& j, const std::string& what) { throw InputError(j.where() + ": " + what); }

double number_in(const Json& j, double lo, double hi) {
    const double x = j.number();
    if (!(x >= lo && x <= hi)) bad(j, "out of range");
    return x;
}
double positive(const Json& j) {
    const double x = j.number();
    if (!(x > 0)) bad(j, "must be positive");
    return x;
}
std::int64_t integer_in(const Json& j, std::int64_t lo, std::int64_t hi) {
    const std::int64_t x = j.integer();
    if (x < lo || x > hi) bad(j, "out of range");
    return x;
}
void constant(const Json& j, std::string_view want) {
    if (j.string() != want) bad(j, "expected '" + std::string(want) + "'");
}
template <std::size_t N>
int index_of(const Json& j, const std::array<std::string_view, N>& names) {
    const auto it = std::find(names.begin(), names.end(), j.string());
    if (it == names.end()) bad(j, "unknown name '" + j.string() + "'");
    return static_cast<int>(it - names.begin());
}
template <std::size_t N>
std::array<double, N> numbers(const Json& j) {
    std::array<double, N> out{};
    const auto& a = j.array(N);
    for (std::size_t i = 0; i < N; ++i) out[i] = a[i].number();
    return out;
}
template <std::size_t N>
std::array<double, N> increasing(const Json& j) {
    const auto out = numbers<N>(j);
    if (!(out[0] > 0)) bad(j, "tenors must be positive");
    for (std::size_t i = 1; i < N; ++i)
        if (!(out[i] > out[i - 1])) bad(j, "must increase");
    return out;
}
template <std::size_t N>
Square<N> matrix(const Json& j) {
    Square<N> m{};
    const auto& rows = j.array(N);
    for (std::size_t i = 0; i < N; ++i) m[i] = numbers<N>(rows[i]);
    return m;
}
template <std::size_t N>
Square<N> correlation(const Json& j) {  // rule 3
    const auto m = matrix<N>(j);
    for (std::size_t i = 0; i < N; ++i) {
        if (m[i][i] != 1.0) bad(j, "diagonal must be 1");
        for (std::size_t k = 0; k < i; ++k)
            if (m[i][k] != m[k][i] || std::abs(m[i][k]) > 1.0) bad(j, "not a symmetric correlation matrix");
    }
    if (min_eigenvalue<N>(m) < 1e-8) bad(j, "smallest eigenvalue is below 1e-8");
    return m;
}

Matrix8 transition(const Json& j) {  // rule 4, one matrix
    const Matrix8 p = matrix<kStates>(j);
    for (std::size_t i = 0; i < kStates; ++i) {
        double sum = 0;
        for (const double x : p[i]) {
            if (!(x >= 0 && x <= 1)) bad(j, "not a probability");
            sum += x;
        }
        if (std::abs(sum - 1.0) > 1e-12) bad(j, "a row does not sum to 1");
    }
    if (p[kDefaultRating][kDefaultRating] != 1.0) bad(j, "D must be absorbing");
    // A worse rating is at least as likely to end at or below any state.
    for (std::size_t i = 1; i < kStates; ++i) {
        double worse = 0, better = 0;
        for (std::size_t s = kStates - 1; s > 0; --s) {
            worse += p[i][s];
            better += p[i - 1][s];
            if (worse < better - 1e-12) bad(j, "a better rating is riskier than a worse one");
        }
    }
    return p;
}
void check_quarters(const Json& where, const Matrix8& q, const Matrix8& y) {  // rule 4, the pair
    const auto times = [](const Matrix8& a, const Matrix8& b) {
        Matrix8 c{};
        for (std::size_t i = 0; i < kStates; ++i)
            for (std::size_t k = 0; k < kStates; ++k)
                for (std::size_t l = 0; l < kStates; ++l) c[i][l] += a[i][k] * b[k][l];
        return c;
    };
    const Matrix8 h = times(q, q), f = times(h, h);
    for (std::size_t i = 0; i < kStates; ++i)
        for (std::size_t k = 0; k < kStates; ++k)
            if (std::abs(f[i][k] - y[i][k]) > 1e-10) bad(where, "p_3m to the fourth power is not p_1y");
}

CreditMeasure measure(const Json& j, const std::string& name, int stream, int pilot) {
    j.only({"steps", "matrix", "books"});
    CreditMeasure m;
    m.name = name;
    m.stream = stream;
    m.pilot_stream = pilot;
    m.steps = static_cast<int>(integer_in(j["steps"], 1, 64));
    static constexpr std::array<std::string_view, 2> kMatrices{"p_1y", "p_3m"};
    m.annual = index_of(j["matrix"], kMatrices) == 0;
    const auto& books = j["books"].array();
    if (books.empty()) bad(j, "no books");
    for (const Json& b : books) {
        bool& on = m.books[static_cast<std::size_t>(index_of(b, kBookNames))];
        if (on) bad(b, "listed twice");
        on = true;
    }
    return m;
}

}  // namespace

Config load_config(const std::filesystem::path& path) {
    const Json j = Json::parse(read_file(path), path.filename().string());
    j.only({"schema", "run_id", "seed", "market_risk", "greeks", "backtest", "credit", "convergence", "ladder"});
    constant(j["schema"], "veririsk.config/1");
    Config c;
    c.seed = static_cast<std::uint64_t>(integer_in(j["seed"], 0, 9007199254740991));

    const Json& mr = j["market_risk"].only({"window", "horizons_days", "var_alpha_bp", "es_alpha_bp", "capital_book"});
    c.window = static_cast<int>(integer_in(mr["window"], 1, 1000000));
    for (const Json& h : mr["horizons_days"].array())
        c.horizons.push_back(static_cast<int>(integer_in(h, 1, 100000)));
    if (c.horizons.empty()) bad(mr, "no horizons");
    c.var_alpha_bp = static_cast<int>(integer_in(mr["var_alpha_bp"], 5000, 9999));
    c.es_alpha_bp = static_cast<int>(integer_in(mr["es_alpha_bp"], 5000, 9999));
    (void)index_of(mr["capital_book"], kBookNames);

    const Json& g = j["greeks"].only({"spot_rel", "vol_abs", "rate_abs", "spread_abs", "convexity_abs"});
    c.greeks = {positive(g["spot_rel"]), positive(g["vol_abs"]), positive(g["rate_abs"]),
                positive(g["spread_abs"]), positive(g["convexity_abs"])};

    const Json& b = j["backtest"].only({"days", "zone_days", "explain_days", "cc_simulations"});
    c.backtest_days = static_cast<int>(integer_in(b["days"], 1, 1000000));
    c.explain_days = static_cast<int>(integer_in(b["explain_days"], 1, 1000000));
    (void)integer_in(b["zone_days"], 1, 1000000);
    (void)integer_in(b["cc_simulations"], 1, 1000000000);

    const Json& cr = j["credit"].only({"alpha_bp", "sigma_r", "rho_r", "defensive", "n_naive", "n_is", "n_pilot", "ec", "irc"});
    const auto paths = [](const Json& n) {
        const std::int64_t x = integer_in(n, 4096, std::int64_t{1} << 32);
        if (x % 4096 != 0) bad(n, "must be a multiple of 4096");
        return x;
    };
    c.credit.alpha_bp = static_cast<int>(integer_in(cr["alpha_bp"], 5000, 9999));
    c.credit.sigma_r = number_in(cr["sigma_r"], 0, 100);
    c.credit.rho_r = number_in(cr["rho_r"], 0, 1);
    c.credit.defensive = number_in(cr["defensive"], 0, 1);
    if (c.credit.defensive <= 0) bad(cr["defensive"], "must be positive");
    c.credit.n_naive = paths(cr["n_naive"]);
    c.credit.n_is = paths(cr["n_is"]);
    c.credit.n_pilot = paths(cr["n_pilot"]);
    c.credit.ec = measure(cr["ec"], "EC", 1, 3);
    c.credit.irc = measure(cr["irc"], "IRC", 2, 4);

    const Json& cv = j["convergence"].only({"n", "replications"});
    for (const Json& n : cv["n"].array()) c.conv_n.push_back(paths(n));
    if (c.conv_n.size() < 3) bad(cv["n"], "needs at least three sizes");
    if (!std::is_sorted(c.conv_n.begin(), c.conv_n.end())) bad(cv["n"], "must increase");
    // Replication r uses stream + 256 r; more than this would still be safe, but is surely a typo.
    c.conv_replications = static_cast<int>(integer_in(cv["replications"], 2, 1000000));

    const Json& l = j["ladder"].only({"spot_pct", "vol_mult", "rate_bp", "spread_mult"});
    const auto grid = [&](std::string_view key, double above) {
        std::vector<double> v;
        for (const Json& x : l[key].array()) {
            v.push_back(x.number());
            if (!(v.back() > above)) bad(x, "would make a price, spread or vol non-positive");
        }
        if (v.size() < 2) bad(l[key], "needs at least two nodes");
        return v;
    };
    c.ladder_spot = grid("spot_pct", -100);
    c.ladder_vol = grid("vol_mult", 0);
    c.ladder_rate = grid("rate_bp", -10000);
    c.ladder_spread = grid("spread_mult", 0);
    return c;
}

Market load_market(const std::filesystem::path& path) {
    const Json j = Json::parse(read_file(path), path.filename().string());
    j.only({"schema", "asof", "currency", "ois", "credit", "equity", "sectors", "sector_corr", "transition"});
    constant(j["schema"], "veririsk.market/1");
    constant(j["currency"], "USD");
    Market m;
    MarketStatics& s = m.statics;
    const auto set = [&](int f, double x) { m.state[static_cast<std::size_t>(f)] = x; };
    s.asof = parse_date(j["asof"].string());

    const Json& ois = j["ois"].only({"tenors", "zero"});
    s.ois_t = increasing<kOis>(ois["tenors"]);
    const auto& zeros = ois["zero"].array(kOis);
    for (int i = 0; i < kOis; ++i) set(f_ois(i), number_in(zeros[static_cast<std::size_t>(i)], -0.05, 0.3));

    // rule 1
    const Json& cr = j["credit"].only({"recovery_quote", "tenors", "spread"});
    s.recovery_quote = number_in(cr["recovery_quote"], 0, 1);
    if (s.recovery_quote >= 1) bad(cr["recovery_quote"], "must be below 1");
    s.cr_t = increasing<kCr>(cr["tenors"]);
    const Json& sp = cr["spread"].only({"AAA", "AA", "A", "BBB", "BB", "B", "CCC"});
    for (int r = 0; r < kRatings; ++r) {
        const auto& row = sp[kRatingNames[static_cast<std::size_t>(r)]].array(kCr);
        double last = 0;
        for (int i = 0; i < kCr; ++i) {
            const auto ui = static_cast<std::size_t>(i);
            const double x = positive(row[ui]);
            set(f_cr(r, i), x);
            if (x * s.cr_t[ui] < last) bad(row[ui], "spread times tenor decreases");
            last = x * s.cr_t[ui];
            if (r > 0 && !(x > m.state[static_cast<std::size_t>(f_cr(r - 1, i))]))
                bad(row[ui], "spreads must rise from AAA to CCC");
        }
    }

    const auto& eq = j["equity"].array(kEq);
    for (int u = 0; u < kEq; ++u) {
        const auto uu = static_cast<std::size_t>(u);
        const Json& e = eq[uu].only({"id", "spot", "div_yield", "vol"});
        s.eq_name[uu] = e["id"].string();
        for (std::size_t k = 0; k < uu; ++k)
            if (s.eq_name[k] == s.eq_name[uu]) bad(e["id"], "listed twice");
        set(f_eq(u), positive(e["spot"]));
        s.div_yield[uu] = e["div_yield"].number();
        const Json& v = e["vol"].only({"expiries", "logm", "sigma"});
        s.vol_t[uu] = increasing<kExp>(v["expiries"]);
        s.vol_k[uu] = numbers<kMny>(v["logm"]);
        for (std::size_t k = 1; k < kMny; ++k)
            if (!(s.vol_k[uu][k] > s.vol_k[uu][k - 1])) bad(v["logm"], "must increase");
        const auto& sigma = v["sigma"].array(kExp);
        // rule 2
        for (int x = 0; x < kExp; ++x) {
            const auto ux = static_cast<std::size_t>(x);
            const auto& row = sigma[ux].array(kMny);
            std::array<double, kMny> call{};
            for (int k = 0; k < kMny; ++k) {
                const auto uk = static_cast<std::size_t>(k);
                const double vol = number_in(row[uk], 0, 5);
                if (vol <= 0) bad(row[uk], "must be positive");
                set(f_iv(u, x, k), vol);
                const double sd = vol * std::sqrt(s.vol_t[uu][ux]);
                if (x > 0) {
                    const double before = m.state[static_cast<std::size_t>(f_iv(u, x - 1, k))];
                    if (sd * sd < before * before * s.vol_t[uu][ux - 1])
                        bad(row[uk], "calendar arbitrage: total variance decreases");
                }
                const double d1 = -s.vol_k[uu][uk] / sd + 0.5 * sd;
                call[uk] = norm_cdf(d1) - std::exp(s.vol_k[uu][uk]) * norm_cdf(d1 - sd);
            }
            for (std::size_t k = 1; k + 1 < kMny; ++k) {
                const double a = std::exp(s.vol_k[uu][k - 1]), b = std::exp(s.vol_k[uu][k]),
                             c = std::exp(s.vol_k[uu][k + 1]);
                if ((call[k + 1] - call[k]) / (c - b) < (call[k] - call[k - 1]) / (b - a))
                    bad(sigma[ux], "butterfly arbitrage: calls are not convex in strike");
            }
        }
    }

    const auto& sectors = j["sectors"].array(kSectors);
    for (std::size_t i = 0; i < kSectors; ++i) constant(sectors[i], kSectorNames[i]);
    s.sector_corr = correlation<kSectors>(j["sector_corr"]);

    const Json& t = j["transition"].only({"states", "generator", "p_3m", "p_1y"});
    const auto& states = t["states"].array(kStates);
    for (std::size_t i = 0; i < kStates; ++i) constant(states[i], kRatingNames[i]);
    (void)matrix<kStates>(t["generator"]);
    s.p_3m = transition(t["p_3m"]);
    s.p_1y = transition(t["p_1y"]);
    check_quarters(t, s.p_3m, s.p_1y);
    return m;
}

Portfolio load_portfolio(const std::filesystem::path& path, const MarketStatics& ms) {
    const Json j = Json::parse(read_file(path), path.filename().string());
    j.only({"schema", "portfolio_id", "issuers", "positions"});
    constant(j["schema"], "veririsk.portfolio/1");
    Portfolio pf;
    std::set<std::string> ids;
    const auto unique = [&](const Json& id) {
        if (!ids.insert(id.string()).second) bad(id, "id is used twice");
        return id.string();
    };
    for (const Json& i : j["issuers"].array()) {
        i.only({"id", "rating", "sector", "rho", "spread_mult"});
        Issuer is;
        is.id = unique(i["id"]);
        is.rating = index_of(i["rating"], kRatingNames);
        is.sector = index_of(i["sector"], kSectorNames);
        is.rho = number_in(i["rho"], 0, 1);
        if (is.rho >= 1) bad(i["rho"], "must be below 1");
        is.spread_mult = positive(i["spread_mult"]);
        pf.issuers.push_back(is);
    }
    const auto years = [&](int day) { return static_cast<double>(day - ms.asof) / kDaysPerYear; };
    const auto future = [&](const Json& d) {
        const int day = parse_date(d.string());
        if (day <= ms.asof) bad(d, "must be after asof");
        return day;
    };
    const auto nonzero = [](const Json& n) {
        const double x = n.number();
        if (x == 0) bad(n, "must not be zero");
        return x;
    };
    const auto set_schedule = [&](Position& p, int maturity, int freq, int stop) {
        p.u.clear();
        for (const int d : schedule(maturity, freq, stop)) p.u.push_back(years(d));
        p.T = years(maturity);
        p.freq = freq;
    };
    const auto frequency = [](const Json& f) {
        const std::int64_t x = f.integer();
        if (x != 1 && x != 2 && x != 4) bad(f, "must be 1, 2 or 4");
        return static_cast<int>(x);
    };
    for (const Json& x : j["positions"].array()) {
        Position p;
        p.id = unique(x["id"]);
        p.type = static_cast<PosType>(index_of(x["type"], kPosTypeNames));
        p.book = static_cast<Book>(index_of(x["book"], kBookNames));
        if (p.is_credit()) {
            const auto it = std::find_if(pf.issuers.begin(), pf.issuers.end(),
                                         [&](const Issuer& i) { return i.id == x["issuer"].string(); });
            if (it == pf.issuers.end()) bad(x["issuer"], "unknown issuer");
            p.issuer = static_cast<int>(it - pf.issuers.begin());
            p.notional = nonzero(x["notional"]);
            p.coupon = number_in(x["coupon"], 0, 10);
            p.recovery = positive(x["recovery"]);
            if (p.recovery >= 1) bad(x["recovery"], "must be below 1");
        }
        switch (p.type) {
            case PosType::Bond:
                x.only({"id", "type", "book", "issuer", "notional", "coupon", "freq", "maturity", "recovery", "basis_bp"});
                p.basis = x["basis_bp"].number() * kBp;
                set_schedule(p, future(x["maturity"]), frequency(x["freq"]), ms.asof);
                break;
            case PosType::Cds:
                x.only({"id", "type", "book", "issuer", "notional", "coupon", "maturity", "recovery"});
                if (p.coupon != 0.01 && p.coupon != 0.05) bad(x["coupon"], "must be 0.01 or 0.05");
                if (pf.issuers[static_cast<std::size_t>(p.issuer)].rating == kDefaultRating)
                    bad(x["issuer"], "a CDS on an issuer already in default");
                set_schedule(p, future(x["maturity"]), 4, ms.asof);
                break;
            case PosType::Irs: {
                x.only({"id", "type", "book", "notional", "fixed_rate", "freq", "start", "maturity", "float_accrued"});
                p.notional = nonzero(x["notional"]);
                p.coupon = x["fixed_rate"].number();
                p.float_accrued = x["float_accrued"].number();
                if (p.float_accrued < 1) bad(x["float_accrued"], "must be at least 1");
                const int maturity = future(x["maturity"]), start = parse_date(x["start"].string());
                const int freq = frequency(x["freq"]);
                if (start >= maturity || schedule(maturity, freq, start).front() != start)
                    bad(x["start"], "must be a whole number of periods before maturity");
                p.started = start <= ms.asof;
                if (!p.started && p.float_accrued != 1) bad(x["float_accrued"], "must be 1 before the start");
                set_schedule(p, maturity, freq, p.started ? ms.asof : start);
                break;
            }
            case PosType::EqOpt: {
                x.only({"id", "type", "book", "underlying", "cp", "strike", "expiry", "quantity"});
                const auto it = std::find(ms.eq_name.begin(), ms.eq_name.end(), x["underlying"].string());
                if (it == ms.eq_name.end()) bad(x["underlying"], "unknown underlying");
                p.underlying = static_cast<int>(it - ms.eq_name.begin());
                static constexpr std::array<std::string_view, 2> kCp{"C", "P"};
                p.w = index_of(x["cp"], kCp) == 0 ? 1.0 : -1.0;
                p.strike = positive(x["strike"]);
                p.notional = nonzero(x["quantity"]);
                p.T = years(future(x["expiry"]));
                break;
            }
        }
        pf.positions.push_back(std::move(p));
    }
    if (pf.issuers.empty() || pf.positions.empty()) bad(j, "empty portfolio");
    return pf;
}

std::vector<StressScenario> load_stress(const std::filesystem::path& path, const MarketStatics& ms) {
    const Json j = Json::parse(read_file(path), path.filename().string());
    j.only({"schema", "scenarios"});
    constant(j["schema"], "veririsk.stress/1");
    std::vector<StressScenario> out;
    for (const Json& x : j["scenarios"].array()) {
        x.only({"id", "description", "market", "copula", "class_corr"});
        StressScenario s;
        s.id = x["id"].string();
        const Json& m = x["market"].only({"ois_add", "spread_mult", "spot_mult", "vol_mult", "bond_basis_add_bp"});
        s.ois_add = numbers<kOis>(m["ois_add"]);
        for (std::size_t r = 0; r < kRatings; ++r) s.spread_mult[r] = positive(m["spread_mult"][kRatingNames[r]]);
        for (std::size_t u = 0; u < kEq; ++u) s.spot_mult[u] = positive(m["spot_mult"][ms.eq_name[u]]);
        if (m["spread_mult"].object().size() != kRatings || m["spot_mult"].object().size() != kEq)
            bad(m, "unknown rating or underlying");
        const auto& v = m["vol_mult"].array(kExp);
        for (std::size_t e = 0; e < kExp; ++e) s.vol_mult[e] = positive(v[e]);
        s.bond_basis_add = m["bond_basis_add_bp"].number() * kBp;
        const Json& c = x["copula"].only({"corr_lambda", "rho_kappa", "generator_up_mult", "generator_down_mult",
                                          "recovery_mult", "p_1y", "p_3m"});
        s.corr_lambda = number_in(c["corr_lambda"], 0, 1);
        s.rho_kappa = number_in(c["rho_kappa"], 0, 1);
        s.recovery_mult = positive(c["recovery_mult"]);
        if (s.recovery_mult > 1) bad(c["recovery_mult"], "must be at most 1");
        (void)positive(c["generator_up_mult"]);
        (void)positive(c["generator_down_mult"]);
        s.p_1y = transition(c["p_1y"]);
        s.p_3m = transition(c["p_3m"]);
        check_quarters(c, s.p_3m, s.p_1y);
        (void)correlation<kClasses>(x["class_corr"]);
        out.push_back(std::move(s));
    }
    if (out.empty()) bad(j, "no scenarios");
    return out;
}

void check_history_ends_today(const History& h, const Market& m) {
    if (h.rows == 0 || parse_date(h.dates.back()) != m.statics.asof)
        throw InputError("history does not end on the market date");
    for (int f = 0; f < kFactors; ++f)
        if (h.at(h.rows - 1, f) != m.state[static_cast<std::size_t>(f)])
            throw InputError("the last row of the history is not today's market (factor " + std::to_string(f) + ")");
}

}  // namespace veririsk
