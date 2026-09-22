#include <cstdint>
#include <cstdlib>
#include <iostream>

#include "gc.h"

int main() {
	uint64_t data[41] = {};
	data[40] = 430952721ULL;
	const quartile_result result = cal_quar_from_array(data, 40);
	std::cout << "full-wgs-total p90=" << result.last10_quar << std::endl;
	return result.last10_quar == 40 ? EXIT_SUCCESS : EXIT_FAILURE;
}
