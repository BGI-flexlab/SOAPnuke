# SOAPnuke 2.1.10 release notes

SOAPnuke 2.1.10 is a maintenance update to the public v2.1.9 source. It includes the accepted percentile and QC-length repairs. It retains the v2.1.9 FASTQ filtering rules, options, batching policy, threading and compression behavior.

## Corrected QC reports

- Quality percentiles now use 64-bit observation counts and overflow-safe rank arithmetic. On a full WGS run, v2.1.9 could print P90 as 0 where the quality histogram gives 40.
- Positional base and quality statistics now track the maximum read length seen by each worker and mate. The old aggregation used a worker's final read length and could omit end positions, especially when a 150-base read was followed by a shorter read.
- The report now sums the original lengths of discarded reads separately for R1 and R2. The old code estimated discarded bases from the number of discarded reads and a representative R1 length.
- Trim-position aggregation keeps original read coordinates. Empty or fully filtered reports avoid undefined percentages.

The cleaned-read content and filtering decisions were unchanged in the accepted ordinary PE/SE `filter` comparisons. The intended differences are corrected native QC reports. Source code for the other v2 modules remains present; the focused release tests cover ordinary PE/SE `filter`, not every specialist mode.

## Version and benchmark identity

This release was prepared from public source commit `2d5b727d6a7451f6188a46360a55bacf7baff158` plus the accepted repairs. The historical full-WGS benchmark used a separately identified **v2.1.9+percentile-fix+qc-length-fix** executable. Its measurements and hashes must retain that identity. No full-WGS timing measurement is claimed for the newly versioned 2.1.10 executable.

See [BUILD.md](BUILD.md) for the source build and tests. This package was prepared for review before any GitHub publication.
