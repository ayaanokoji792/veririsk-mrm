// Proleptic Gregorian dates as days since 1970-01-01 (Hinnant's algorithm), and roll-back schedules.
#pragma once

#include <string>
#include <string_view>
#include <vector>

namespace veririsk {

int days_from_civil(int y, int m, int d);
void civil_from_days(int days, int& y, int& m, int& d);
int days_in_month(int y, int m);

/// Strict YYYY-MM-DD. Throws InputError on anything else, impossible dates included.
int parse_date(std::string_view s);
std::string format_date(int days);

/// `maturity` moved back by `months`, keeping its day or the last day of a shorter month.
int step_back(int maturity, int months);

/// U_0..U_n as day numbers: the first date on or before `stop`, then every later one.
std::vector<int> schedule(int maturity, int freq, int stop);

}  // namespace veririsk
