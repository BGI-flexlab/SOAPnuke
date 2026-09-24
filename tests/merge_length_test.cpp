#include <cstdlib>
#include <iostream>

#include "peprocess.h"
#include "seprocess.h"

static void require(bool condition, const char *message)
{
	if (!condition)
	{
		std::cerr << message << std::endl;
		std::exit(EXIT_FAILURE);
	}
}

int main()
{
	C_global_parameter gp;
	gp.threads_num = 3;
	gp.maxBaseQuality = 42;
	peProcess pe(gp);
	C_fastq_file_stat raw1(gp), raw2(gp), clean1(gp), clean2(gp), later1(gp), later2(gp), empty1(gp), empty2(gp);
	C_filter_stat filters;
	C_filter_stat empty_filters;

	// Worker 0 observed longer reads before its final 146/147-base pair.
	raw1.gs.read_max_length = clean1.gs.read_max_length = 150;
	raw1.gs.read_length = clean1.gs.read_length = 146;
	raw2.gs.read_max_length = clean2.gs.read_max_length = 149;
	raw2.gs.read_length = clean2.gs.read_length = 147;
	raw1.bs.position_acgt_content[149][0] = 1;
	raw1.qs.position_qual[149][40] = 1;
	raw1.gs.trim_position_max = 1000;
	raw1.ts.ta[1000] = 1;
	raw2.bs.position_acgt_content[148][0] = 1;
	raw2.qs.position_qual[148][40] = 1;
	raw2.gs.trim_position_max = 149;
	raw2.ts.ta[149] = 2;
	clean2.bs.position_acgt_content[148][0] = 1;
	clean2.qs.position_qual[148][40] = 1;
	filters.filtered_bases1 = 137;
	filters.filtered_bases2 = 139;
	pe.update_stat(raw1, raw2, filters, "raw");
	pe.update_stat(clean1, clean2, filters, "clean");
	later1.gs.read_max_length = later1.gs.read_length = 150;
	later2.gs.read_max_length = later2.gs.read_length = 149;
	later1.bs.position_acgt_content[149][0] = 1;
	later1.qs.position_qual[149][40] = 1;
	later2.bs.position_acgt_content[148][0] = 1;
	later2.qs.position_qual[148][40] = 1;
	pe.update_stat(later1, later2, empty_filters, "raw");
	pe.update_stat(empty1, empty2, empty_filters, "raw");
	require(pe.gv.raw1_stat.gs.read_max_length == 150, "PE R1 maximum lost");
	require(pe.gv.raw1_stat.bs.position_acgt_content[149][0] == 2, "PE R1 terminal base lost");
	require(pe.gv.raw1_stat.qs.position_qual[149][40] == 2, "PE R1 terminal quality lost");
	require(pe.gv.raw1_stat.ts.ta[1000] == 1, "PE inclusive trim position lost");
	require(pe.gv.raw2_stat.gs.read_max_length == 149, "PE R2 maximum lost");
	require(pe.gv.raw2_stat.qs.position_qual[148][40] == 2, "PE R2 terminal quality lost");
	require(pe.gv.clean2_stat.qs.position_qual[148][40] == 1, "PE clean R2 terminal quality lost");
	require(pe.gv.fs.filtered_bases1 == 137 && pe.gv.fs.filtered_bases2 == 139, "PE discarded bases lost");
	peProcess reverse(gp);
	reverse.update_stat(later1, later2, empty_filters, "raw");
	reverse.update_stat(raw1, raw2, filters, "raw");
	reverse.update_stat(empty1, empty2, empty_filters, "raw");
	require(reverse.gv.raw1_stat.bs.position_acgt_content[149][0] == pe.gv.raw1_stat.bs.position_acgt_content[149][0], "PE R1 merge order changed terminal base");
	require(reverse.gv.raw2_stat.qs.position_qual[148][40] == pe.gv.raw2_stat.qs.position_qual[148][40], "PE R2 merge order changed terminal quality");
	require(reverse.gv.raw1_stat.gs.read_max_length == pe.gv.raw1_stat.gs.read_max_length &&
		reverse.gv.raw2_stat.gs.read_max_length == pe.gv.raw2_stat.gs.read_max_length, "PE merge order changed mate maxima");
	pe.update_stat(raw1, raw2, empty_filters, "trim");
	pe.update_stat(empty1, empty2, empty_filters, "trim");
	require(pe.gv.trim1_stat.gs.trim_position_max == 1000 && pe.gv.trim1_stat.ts.ta[1000] == 1,
		"PE trim R1 original-coordinate position lost");
	require(pe.gv.trim2_stat.gs.trim_position_max == 149 && pe.gv.trim2_stat.ts.ta[149] == 2,
		"PE trim R2 original-coordinate position lost");

	seProcess se(gp);
	C_fastq_file_stat se_raw(gp), se_empty(gp);
	C_filter_stat se_filters;
	se_raw.gs.read_max_length = 150;
	se_raw.gs.read_length = 146;
	se_raw.bs.position_acgt_content[149][0] = 1;
	se_raw.qs.position_qual[149][40] = 1;
	se_filters.filtered_bases1 = 137;
	se.update_stat(se_raw, se_filters, "raw");
	se.update_stat(se_empty, empty_filters, "raw");
	require(se.gv.raw1_stat.gs.read_max_length == 150, "SE maximum lost");
	require(se.gv.raw1_stat.qs.position_qual[149][40] == 1, "SE terminal quality lost");
	require(se.gv.fs.filtered_bases1 == 137, "SE discarded bases lost");
	se_raw.gs.trim_position_max = 150;
	se_raw.ts.ta[150] = 1;
	se.update_stat(se_raw, empty_filters, "trim");
	require(se.gv.trim1_stat.gs.trim_position_max == 150 && se.gv.trim1_stat.ts.ta[150] == 1,
		"SE trim original-coordinate position lost");
	std::cout << "PE/SE worker merge PASS" << std::endl;
}
