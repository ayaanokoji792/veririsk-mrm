#include "veririsk/dates.hpp"

#include <algorithm>
#include <cstdio>

#include "veririsk/types.hpp"

namespace veririsk {

int days_from_civil(int y, int m, int d) {
    y -= m <= 2;
    const int era = (y >= 0 ? y : y - 399) / 400;
    const int yoe = y - era * 400;
    const int doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
    const int doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    return era * 146097 + doe - 719468;
}

void civil_from_days(int days, int& y, int& m, int& d) {
    const int z = days + 719468;
    const int era = (z >= 0 ? z : z - 146096) / 146097;
    const int doe = z - era * 146097;
    const int yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    const int doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    const int mp = (5 * doy + 2) / 153;
    d = doy - (153 * mp + 2) / 5 + 1;
    m = mp < 10 ? mp + 3 : mp - 9;
    y = yoe + era * 400 + (m <= 2);
}

int days_in_month(int y, int m) {
    static constexpr int kDays[] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    const bool leap = (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
    return kDays[m - 1] + (m == 2 && leap ? 1 : 0);
}

int parse_date(std::string_view s) {
    const auto bad = [&]() -> InputError { return InputError("not a date: '" + std::string(s) + "'"); };
    if (s.size() != 10 || s[4] != '-' || s[7] != '-') throw bad();
    int part[3] = {0, 0, 0};
    for (std::size_t i = 0, k = 0; i < 10; ++i) {
        if (i == 4 || i == 7) {
            ++k;
            continue;
        }
        if (s[i] < '0' || s[i] > '9') throw bad();
        part[k] = part[k] * 10 + (s[i] - '0');
    }
    if (part[1] < 1 || part[1] > 12 || part[2] < 1 || part[2] > days_in_month(part[0], part[1]))
        throw bad();
    return days_from_civil(part[0], part[1], part[2]);
}

std::string format_date(int days) {
    int y = 0, m = 0, d = 0;
    civil_from_days(days, y, m, d);
    char buf[48];
    std::snprintf(buf, sizeof buf, "%04d-%02d-%02d", y, m, d);
    return buf;
}

int step_back(int maturity, int months) {
    int y = 0, m = 0, d = 0;
    civil_from_days(maturity, y, m, d);
    const int total = y * 12 + (m - 1) - months;
    y = total / 12;
    m = total % 12 + 1;
    return days_from_civil(y, m, std::min(d, days_in_month(y, m)));
}

std::vector<int> schedule(int maturity, int freq, int stop) {
    // Each date steps from maturity itself, never from the previous date: 31 August stepped back
    // twice must not remember the February in between.
    std::vector<int> out{maturity};
    for (int i = 1; out.back() > stop; ++i) out.push_back(step_back(maturity, i * 12 / freq));
    std::reverse(out.begin(), out.end());
    return out;
}

}  // namespace veririsk
