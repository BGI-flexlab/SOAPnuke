#!/usr/bin/env python3
"""Exercise real SOAPnuke filtering and positional report code on unequal reads."""

import argparse
import gzip
import json
import pathlib
import subprocess


def records(path, reads, mate):
    with path.open("w", encoding="ascii") as stream:
        for index, (length, base) in enumerate(reads):
            stream.write(f"@test{index}/{mate}\n" + base * length + "\n+\n" + "I" * length + "\n")


def last_position(path):
    lines = path.read_text(encoding="ascii").splitlines()
    return int(lines[-1].split("\t", 1)[0])


def quality_count_at(path, position, quality, section="raw"):
    lines = path.read_text(encoding="ascii").splitlines()
    start = 0 if section == "raw" else next(index for index, line in enumerate(lines)
                                           if line.startswith("#clean fastq"))
    header = lines[start + 1].split("\t")
    column = header.index(f"Q{quality}")
    row = next(line.split("\t") for line in lines[start + 2:]
               if line.startswith(f"{position}\t"))
    return int(row[column])


def filtered_bases(path):
    line = next(line for line in path.read_text(encoding="ascii").splitlines()
                if line.startswith("Number of filtered bases\t"))
    return [int(field.split()[0]) for field in line.split("\t")[1::2]]


def run(executable, directory, threads, reads1, reads2):
    case = directory / f"t{threads}"
    case.mkdir(parents=True, exist_ok=True)
    input1, input2 = case / "r1.fastq", case / "r2.fastq"
    records(input1, reads1, 1)
    records(input2, reads2, 2)
    out = case / "out"
    out.mkdir()
    command = [str(executable), "filter", "-1", str(input1), "-2", str(input2),
               "-C", "clean.1.fastq.gz", "-D", "clean.2.fastq.gz", "-o", str(out),
               "-T", str(threads), "-l", "5", "-q", "0.5", "-n", "0.05", "-4", "30",
               "-c", str(pathlib.Path(__file__).parents[1] / "tests" / "phred33.conf")]
    completed = subprocess.run(command, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    (case / "command.json").write_text(json.dumps({"argv": command, "exit_code": completed.returncode}, indent=2))
    for mate, reads in ((1, reads1), (2, reads2)):
        maximum = max(length for length, _ in reads)
        assert last_position(out / f"Base_distributions_by_read_position_{mate}.txt") == maximum
        assert quality_count_at(out / f"Base_quality_value_distribution_by_read_position_{mate}.txt", maximum, 40) == 1
        assert quality_count_at(out / f"Base_quality_value_distribution_by_read_position_{mate}.txt", maximum, 40, "clean") == 1
        with gzip.open(out / f"clean.{mate}.fastq.gz", "rt", encoding="ascii") as stream:
            assert sum(1 for _ in stream) == 8
    assert filtered_bases(out / "Basic_Statistics_of_Sequencing_Quality.txt") == [137, 139]
    for mate, expected in ((1, 150), (2, 149)):
        assert last_position(out / f"Statistics_of_Trimming_Position_of_Reads_{mate}.txt") == expected


def run_se(executable, directory, reads, threads):
    case = directory / f"se_t{threads}"
    case.mkdir(parents=True, exist_ok=True)
    input1 = case / "r1.fastq"
    records(input1, reads, 1)
    out = case / "out"
    out.mkdir()
    command = [str(executable), "filter", "-1", str(input1), "-C", "clean.fastq.gz",
               "-o", str(out), "-T", str(threads), "-l", "5", "-q", "0.5", "-n", "0.05",
               "-4", "30", "-c", str(pathlib.Path(__file__).parents[1] / "tests" / "phred33.conf")]
    completed = subprocess.run(command, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    (case / "command.json").write_text(json.dumps({"argv": command, "exit_code": completed.returncode}, indent=2))
    assert last_position(out / "Base_distributions_by_read_position_1.txt") == 150
    assert quality_count_at(out / "Base_quality_value_distribution_by_read_position_1.txt", 150, 40) == 1
    assert filtered_bases(out / "Basic_Statistics_of_Sequencing_Quality.txt") == [137]
    assert last_position(out / "Statistics_of_Trimming_Position_of_Reads_1.txt") == 150


def run_all_filtered(executable, directory):
    case = directory / "all_filtered"
    case.mkdir(parents=True, exist_ok=True)
    input1, input2 = case / "r1.fastq", case / "r2.fastq"
    records(input1, [(150, "N"), (146, "N")], 1)
    records(input2, [(149, "N"), (147, "N")], 2)
    out = case / "out"
    out.mkdir()
    command = [str(executable), "filter", "-1", str(input1), "-2", str(input2),
               "-C", "clean.1.fastq.gz", "-D", "clean.2.fastq.gz", "-o", str(out),
               "-T", "1", "-l", "5", "-q", "0.5", "-n", "0.05", "-4", "30",
               "-c", str(pathlib.Path(__file__).parents[1] / "tests" / "phred33.conf")]
    completed = subprocess.run(command, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    (case / "command.json").write_text(json.dumps({"argv": command, "exit_code": completed.returncode}, indent=2))
    report = (out / "Basic_Statistics_of_Sequencing_Quality.txt").read_text(encoding="ascii")
    assert filtered_bases(out / "Basic_Statistics_of_Sequencing_Quality.txt") == [296, 296]
    assert "nan" not in report.lower()
    assert "0 (0.00%)" in report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("executable", type=pathlib.Path)
    parser.add_argument("scratch", type=pathlib.Path)
    args = parser.parse_args()
    r1 = [(150, "A"), (146, "A"), (137, "N")]
    r2 = [(149, "A"), (147, "A"), (139, "N")]
    run(args.executable, args.scratch, 1, r1, r2)
    run(args.executable, args.scratch, 8, r1, r2)
    run_se(args.executable, args.scratch, r1, 1)
    run_se(args.executable, args.scratch, r1, 8)
    run_all_filtered(args.executable, args.scratch)


if __name__ == "__main__":
    main()
