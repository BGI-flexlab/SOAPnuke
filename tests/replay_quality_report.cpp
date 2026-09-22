#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gc.h"

namespace {

std::vector<std::string> split_tabs(const std::string &line) {
	std::vector<std::string> fields;
	std::string field;
	std::stringstream input(line);
	while (std::getline(input, field, '\t')) {
		fields.push_back(field);
	}
	return fields;
}

std::string basename(const std::string &path) {
	const std::string::size_type slash = path.find_last_of('/');
	return slash == std::string::npos ? path : path.substr(slash + 1);
}

void replay(const std::string &path, std::ostream &output) {
	std::ifstream input(path.c_str());
	if (!input) {
		throw std::runtime_error("cannot open quality report: " + path);
	}
	const std::string report = basename(path);
	const std::string mate = report.find("_2.txt") != std::string::npos ? "2" : "1";
	std::string section;
	std::string line;
	while (std::getline(input, line)) {
		if (line.compare(0, 4, "#raw") == 0 && line.find("quality") != std::string::npos) {
			section = "raw";
			continue;
		}
		if (line.compare(0, 6, "#clean") == 0 && line.find("quality") != std::string::npos) {
			section = "clean";
			continue;
		}
		if (line.compare(0, 3, "Pos") == 0 || section.empty()) {
			continue;
		}
		const std::vector<std::string> fields = split_tabs(line);
		if (fields.size() != 48 || fields[0].empty() ||
			(fields[0][0] < '0' || fields[0][0] > '9')) {
			continue;
		}
		uint64_t bins[41] = {};
		for (int i = 0; i < 41; ++i) {
			bins[i] = static_cast<uint64_t>(std::stoull(fields[i + 1]));
		}
#ifdef V219_LAST_INDEX
		const quartile_result result = cal_quar_from_array(bins, 40);
#else
		const quartile_result result = cal_quar_from_array(bins, 41);
#endif
		uint64_t total = 0;
		for (int i = 0; i < 41; ++i) {
			total += bins[i];
		}
		output << report << '\t' << mate << '\t' << section << '\t'
			<< fields[0] << '\t' << total << '\t'
			<< std::fixed << std::setprecision(2) << result.mean << '\t'
			<< std::setprecision(0) << result.median << '\t'
			<< result.lower_quar << '\t' << result.upper_quar << '\t'
			<< result.first10_quar << '\t' << result.last10_quar << '\n';
	}
}

} // namespace

int main(int argc, char **argv) {
	if (argc != 4) {
		std::cerr << "usage: replay_quality_report REPORT1 REPORT2 OUTPUT\n";
		return 2;
	}
	try {
		std::ofstream output(argv[3]);
		if (!output) {
			throw std::runtime_error("cannot open replay output");
		}
		output << "report\tmate\tsection\tposition\ttotal\tmean\tmedian\tlower_quartile\tupper_quartile\tp10\tp90\n";
		replay(argv[1], output);
		replay(argv[2], output);
	} catch (const std::exception &error) {
		std::cerr << error.what() << '\n';
		return 1;
	}
	return 0;
}
