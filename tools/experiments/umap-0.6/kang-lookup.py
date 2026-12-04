"""Run the paired Kang comparison from a prepared scratch directory."""
import csv
import hashlib
import os
import subprocess
import sys
from pathlib import Path


work, output = map(Path, sys.argv[1:])
command = ["Rscript", "--vanilla", str(Path(__file__).with_suffix(".R"))]
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.sha256(stream.read()).hexdigest()


input_sha = digest(work / "input.rds")
ref_sha = digest(work / "reference.rds")
with output.open("x") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["seed", "run_order", "coefficients", "layout_seconds",
                     "peak_rss_mib", "recall5", "recall15", "triplet_agreement",
                     "embedding_triplet_ties", "eligible_triplets", "input_sha256",
                     "reference_sha256", "embedding_sha256"])
    for seed in range(41, 47):
        modes = ["exact", "lookup"] if seed % 2 else ["lookup", "exact"]
        for order, mode in enumerate(modes, 1):
            with (work / "time.txt").open("w") as timer:
                proc = subprocess.Popen(command + ["fit", str(work), mode, str(seed)],
                                        env=env, stdout=timer)
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
                if proc.returncode:
                    raise RuntimeError(f"Fit failed for {mode} seed {seed}")
            seconds = float((work / "time.txt").read_text())
            peak = usage.ru_maxrss / (1048576 if sys.platform == "darwin" else 1024)
            scores = subprocess.check_output(command + ["score", str(work)],
                                             env=env, text=True).split()
            if len(scores) != 5:
                raise ValueError(scores)
            embedding = (work / "embedding.rds").rename(work / f"{seed}-{mode}.rds")
            writer.writerow([seed, order, mode, seconds, round(peak, 3), *scores,
                             input_sha, ref_sha, digest(embedding)])
            stream.flush()
if digest(work / "input.rds") != input_sha or digest(work / "reference.rds") != ref_sha:
    raise RuntimeError("Inputs changed during the comparison")
