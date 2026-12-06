#!/usr/bin/env python3
"""Run the task-local Deep6 predictor on contiguous FASTA chunks."""

import argparse
import os
import shutil
import signal
import subprocess
import sys
import tempfile
from pathlib import Path


SCORE_HEADER = b"name\tlength\tduplo\teuk\tmono\tpro\tribo\tvari"


def split_fasta(fasta, directory, workers):
    with fasta.open("rb") as source:
        record_count = sum(line.startswith(b">") for line in source)
        if not record_count:
            raise ValueError("The Deep6 input FASTA has no records.")
        workers = min(workers, record_count)
        size, extra = divmod(record_count, workers)
        source.seek(0)
        line = source.readline()
        shards = []
        for index in range(workers):
            shard = directory / "part-{:06d}.fasta".format(index + 1)
            with shard.open("wb") as output:
                for _ in range(size + (index < extra)):
                    if not line.startswith(b">"):
                        raise ValueError("Invalid or changed Deep6 input FASTA.")
                    output.write(line)
                    line = source.readline()
                    while line and not line.startswith(b">"):
                        output.write(line)
                        line = source.readline()
            shards.append(shard)
        if line:
            raise ValueError("Deep6 input FASTA changed during splitting.")
    return shards


def score_path(directory, fasta, minimum_length):
    return directory / "{}_predict_{}bp_deep6.txt".format(fasta.name, minimum_length)


def predict(args, inputs, directory):
    env = os.environ.copy()
    env.update(
        CUDA_VISIBLE_DEVICES="-1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        TF_NUM_INTRAOP_THREADS="1",
        TF_NUM_INTEROP_THREADS="1",
    )
    processes = []
    print("Deep6 workers started: {}".format(len(inputs)), flush=True)
    try:
        for fasta in inputs:
            command = [
                sys.executable, "-B", str(args.predictor),
                "-i", str(fasta), "-l", str(args.minimum_length),
                "-m", str(args.models), "-o", str(directory),
            ]
            processes.append((fasta, subprocess.Popen(command, env=env)))
        for fasta, process in processes:
            status = process.wait()
            if status:
                raise RuntimeError("Deep6 failed for {} with exit code {}.".format(fasta, status))
    finally:
        running = [process for _, process in processes if process.poll() is None]
        for process in running:
            process.terminate()
        for process in running:
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()


def run(args):
    if args.workers == 1:
        predict(args, [args.input], args.output_dir)
        return

    with tempfile.TemporaryDirectory(prefix="deep6-parts-", dir=str(args.output_dir)) as work:
        directory = Path(work)
        shards = split_fasta(args.input, directory, args.workers)
        predict(args, shards, directory)
        merged = score_path(args.output_dir, args.input, args.minimum_length)
        staged = directory / "merged.tsv"
        with staged.open("wb") as output:
            for index, shard in enumerate(shards):
                scores = score_path(directory, shard, args.minimum_length)
                with scores.open("rb") as source:
                    header = source.readline()
                    if header.rstrip(b"\r\n") != SCORE_HEADER:
                        raise ValueError("Unexpected Deep6 score header in {}.".format(scores))
                    if index == 0:
                        output.write(header)
                    shutil.copyfileobj(source, output)
        os.replace(str(staged), str(merged))


def stop(signum, _frame):
    raise SystemExit(128 + signum)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictor", required=True, type=Path)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--models", required=True, type=Path)
    parser.add_argument("--minimum-length", required=True, type=int)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--workers", required=True, type=int)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be at least 1")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    signal.signal(signal.SIGTERM, stop)
    try:
        run(args)
    except (OSError, ValueError, RuntimeError) as error:
        raise SystemExit("ERROR: " + str(error))


if __name__ == "__main__":
    main()
