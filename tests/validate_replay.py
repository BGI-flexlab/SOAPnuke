#!/usr/bin/env python3
import csv
import sys
from decimal import Decimal


def main():
	if len(sys.argv) != 3:
		raise SystemExit("usage: validate_replay.py ACTUAL EXPECTED")
	with open(sys.argv[1], newline="") as stream:
		actual_rows = {
			(tuple(row[key] for key in ("report", "mate", "section", "position"))): row
			for row in csv.DictReader(stream, delimiter="\t")
		}
	with open(sys.argv[2], newline="") as stream:
		expected_rows = list(csv.DictReader(stream, delimiter="\t"))
	if len(expected_rows) != 600:
		raise SystemExit("expected exactly 600 saved full-WGS quality rows")
	fields = ("mean", "median", "lower_quartile", "upper_quartile", "p10", "p90")
	failures = []
	for expected in expected_rows:
		key = tuple(expected[name] for name in ("report", "mate", "section", "position"))
		actual = actual_rows.get(key)
		if actual is None:
			failures.append((key, "missing"))
			continue
		for field in fields:
			if Decimal(actual[field]) != Decimal(expected["expected_" + field]):
				failures.append((key, field, actual[field], expected["expected_" + field]))
	if len(actual_rows) != 600 or len(actual_rows) != len(expected_rows) or failures:
		print("rows=%d expected=%d failures=%d FAIL" %
			(len(actual_rows), len(expected_rows), len(failures)))
		for failure in failures[:10]:
			print("\t", failure)
		return 1
	print("rows=%d expected=%d failures=0 PASS" % (len(actual_rows), len(expected_rows)))
	return 0


if __name__ == "__main__":
	raise SystemExit(main())
