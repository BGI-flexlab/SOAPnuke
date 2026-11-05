# Build SOAPnuke 2.1.10

Build on a Linux system with GNU Make, a C++11 compiler, zlib development headers and pthread support:

```sh
make
./SOAPnuke filter -v
```

The upstream CLI exits with status 1 after displaying version or help text; this behavior was not changed for the maintenance release.

The default Makefile build uses `USEHTS=false`, as in v2.1.9. The `filterHts` source remains in the tree; this release package's executable and focused tests were built with the default setting. The other upstream modules remain in the source tree.

Run the focused production-routine and compact saved-histogram tests:

```sh
tests/run_percentile_test.sh
tests/run_saved_report_replay.sh
python3 tests/qc_length_regression.py ./SOAPnuke .scratch/tmp/qc-length-cli
```

The saved-report test uses two compact aggregate WGS quality reports and an independently calculated expected table in `tests/data/`. It calls the current `cal_quar_from_array` implementation for all 600 rows. Test results and the compiler and executable hashes for this prepared build are recorded in the release package outside the source archive.
