#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>

#include "gc.h"

namespace {

struct Expected {
	const char *name;
	uint64_t total;
	int mean;
	int median;
	int lower;
	int upper;
	int p10;
	int p90;
};

bool check_result(const Expected &expected, const quartile_result &actual) {
	const bool ok = actual.mean == expected.mean &&
		actual.median == expected.median &&
		actual.lower_quar == expected.lower &&
		actual.upper_quar == expected.upper &&
		actual.first10_quar == expected.p10 &&
		actual.last10_quar == expected.p90;
	std::cout << expected.name << " total=" << expected.total
		<< " mean=" << actual.mean
		<< " median=" << actual.median
		<< " lower=" << actual.lower_quar
		<< " upper=" << actual.upper_quar
		<< " p10=" << actual.first10_quar
		<< " p90=" << actual.last10_quar
		<< (ok ? " PASS" : " FAIL") << std::endl;
	return ok;
}

bool check_all_at_quality(uint64_t total, const char *name) {
	uint64_t data[41] = {};
	data[40] = total;
	const Expected expected = {name, total, 40, 40, 40, 40, 40, 40};
	return check_result(expected, cal_quar_from_array(data, 40));
}

} // namespace

int main() {
	bool ok = true;
	uint64_t mixed[41] = {};
	mixed[10] = 4;
	mixed[20] = 4;
	mixed[30] = 4;
	mixed[40] = 4;
	ok = check_result({"mixed", 16, 25, 30, 20, 40, 10, 40},
		cal_quar_from_array(mixed, 40)) && ok;

	uint64_t one[41] = {};
	one[7] = 1;
	ok = check_result({"single", 1, 7, 7, 7, 7, 7, 7},
		cal_quar_from_array(one, 40)) && ok;

	uint64_t gapped[41] = {};
	gapped[3] = 5;
	gapped[10] = 5;
	ok = check_result({"gapped", 10, 6, 10, 3, 10, 3, 10},
		cal_quar_from_array(gapped, 40)) && ok;

	uint64_t empty[41] = {};
	const quartile_result empty_result = cal_quar_from_array(empty, 40);
	const bool empty_ok = empty_result.mean == 0 &&
		empty_result.median == 40 && empty_result.lower_quar == 40 &&
		empty_result.upper_quar == 40 && empty_result.first10_quar == 40 &&
		empty_result.last10_quar == 40;
	std::cout << "empty mean=" << empty_result.mean
		<< (empty_ok ? " PASS" : " FAIL") << std::endl;
	ok = empty_ok && ok;

	ok = check_all_at_quality(238609294ULL, "p90-boundary-safe") && ok;
	ok = check_all_at_quality(238609295ULL, "p90-boundary-overflow") && ok;
	ok = check_all_at_quality(715827882ULL, "p75-boundary-safe") && ok;
	ok = check_all_at_quality(715827883ULL, "p75-boundary-overflow") && ok;
	ok = check_all_at_quality(2147483648ULL, "above-int32") && ok;
	ok = check_all_at_quality(430952721ULL, "full-wgs-total") && ok;
	uint64_t large_cumulative[41] = {};
	large_cumulative[10] = 2147483647ULL;
	large_cumulative[40] = 2ULL;
	ok = check_result({"large-cumulative", 2147483649ULL, 10, 10, 10, 10, 10, 10},
		cal_quar_from_array(large_cumulative, 40)) && ok;
	uint64_t near_u64_max[41] = {};
	near_u64_max[1] = std::numeric_limits<uint64_t>::max() - 1;
	ok = check_result({"near-u64-max", std::numeric_limits<uint64_t>::max() - 1,
		1, 1, 1, 1, 1, 1}, cal_quar_from_array(near_u64_max, 40)) && ok;
	return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
