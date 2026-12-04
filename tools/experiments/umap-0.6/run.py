"""Run one graph at a time and record peak RSS for each fresh fit process."""
import argparse
import csv
from filecmp import cmp
from hashlib import md5
from itertools import permutations
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("dataset", choices=["iris", "mnist", "fashion"])
parser.add_argument("work", type=Path)
parser.add_argument("output", type=Path)
parser.add_argument("--epochs", type=int, default=200)
parser.add_argument("--seeds", type=int, nargs="+", default=[41, 42, 43])
parser.add_argument("--threads", type=int, default=4)
parser.add_argument("--components", type=int, choices=[2, 3, 10], default=2)
mode = parser.add_mutually_exclusive_group()
mode.add_argument("--attraction", action="store_true", help="include attraction + repulsion lookup")
parser.add_argument("--spectral", action="store_true", help="use a spectral start for coefficient or stacked comparisons")
mode.add_argument("--profile", action="store_true")
mode.add_argument("--accumulation", action="store_true", help="compare generic and source-local batch Adam")
mode.add_argument("--stacked", action="store_true", help="cross accumulation with exact or two-table coefficients")
mode.add_argument("--graph", choices=["profile", "direct", "fused"])
args = parser.parse_args()
if args.spectral and (args.attraction or args.profile or args.accumulation or args.graph):
    parser.error("--spectral can be used alone or with --stacked")
if args.components != 2 and not (args.accumulation or args.stacked):
    parser.error("--components 3 or 10 requires --accumulation or --stacked")
experiment = Path(__file__).resolve().with_name("experiment.R")
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1")
command = ["Rscript", "--vanilla", str(experiment)]
inputs = [args.dataset, str(args.work)]
variants = ["pcg_profile", "tau_profile"] if args.profile else ["exact", "approx", "lookup"]
four_way = args.attraction or (args.spectral and not args.stacked)
if four_way:
    variants.append("lookup_both")
local_method = f"local_{args.components}d"
input_suffix = f"input-{args.components}d" if args.components != 2 else "input"
if args.spectral:
    input_suffix = f"spectral-{input_suffix}"
if args.accumulation:
    variants = ["generic", local_method]
if args.stacked:
    variants = [(loop, coeff) for coeff in ("exact", "lookup_both")
                for loop in ("generic", local_method)]

def measure(command):
    # Use temporary files so long diagnostics never block wait4 on a full pipe.
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        child = subprocess.Popen(command, env=env, stdout=out, stderr=err)
        _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
        err.seek(0)
        diagnostic = err.read().decode()
        if child.returncode:
            raise RuntimeError(diagnostic)
        out.seek(0)
        response = out.read().decode().split()
    peak = usage.ru_maxrss / (1024**2 if sys.platform == "darwin" else 1024)
    return response, round(peak, 2), diagnostic


def fit(method, seed, coefficients=None):
    fit_command = command + ["fit"] + inputs + [method, str(seed), str(args.epochs), str(args.threads)]
    if coefficients is not None:
        fit_command.extend([input_suffix, coefficients])
    elif args.spectral or args.components != 2:
        fit_command.append(input_suffix)
    (elapsed,), peak, diagnostic = measure(fit_command)
    match = re.search(r"batch_reseed_seconds=([\d.]+)", diagnostic)
    if bool(match) != args.profile:
        raise RuntimeError(f"Unexpected reseed diagnostic: {diagnostic!r}")
    if (args.accumulation or args.stacked) and f"Benchmark batch accumulator: {method}\n" not in diagnostic:
        raise RuntimeError(f"Warm-up did not select {method}: {diagnostic}")
    if args.stacked and ("Experimental attraction and repulsion lookup" in diagnostic) != (coefficients == "lookup_both"):
        raise RuntimeError(f"Unexpected coefficient method for {coefficients}: {diagnostic}")
    score = subprocess.check_output(command + ["score"] + inputs, env=env, text=True).split()
    if len(score) != 4:
        raise ValueError(score)
    if args.accumulation or args.stacked:
        (args.work / f"{args.dataset}-embedding.rds").replace(accumulation_file(method, seed, coefficients))
    return [args.dataset, seed, args.epochs, args.threads, method, float(elapsed),
            peak, *score, float(match[1]) if match else ""]


def accumulation_file(method, seed, coefficients=None):
    shape = f"-{args.components}d" if args.components != 2 else ""
    if args.spectral:
        shape = f"-spectral-{args.components}d"
    suffix = f"-{coefficients}" if coefficients else ""
    return args.work / f"{args.dataset}{shape}-{seed}-{args.threads}-{method}{suffix}.rds"


with args.output.open("x", newline="") as output:
    rows = csv.writer(output, lineterminator="\n")
    start_metadata = []
    metadata_columns = []
    if args.spectral or args.components != 2 or args.stacked:
        bundle = args.work / f"{args.dataset}-{input_suffix}.rds"
        if args.spectral and (not args.stacked or not bundle.exists()):
            setup = command + ["prepare-spectral"] + inputs + [str(args.components)]
            (seconds, digest), peak, diagnostic = measure(setup)
            print(diagnostic, end="", flush=True)
            print(f"Spectral initialization: {seconds} s, process peak {peak} MiB, input MD5 {digest}", flush=True)
        else:
            digest = md5(bundle.read_bytes()).hexdigest()
        if args.stacked:
            metadata_columns.append("coefficients")
            if args.spectral:
                metadata_columns.append("init")
                start_metadata.append("spectral")
        if args.components != 2 or (args.stacked and args.spectral):
            metadata_columns.append("components")
            start_metadata.append(args.components)
        metadata_columns.append("input_md5")
        start_metadata.append(digest)
    if args.graph:
        variants = ["current", "cached"]
        if args.graph == "fused":
            variants.append("fused")
            graph_orders = list(permutations(variants))
            reference_digest = None
        blocks = range(1, 7)
        rows.writerow(["dataset", "block", "method", "graph_s", "union_s", "peak_rss_mib", "graph_md5"])
    else:
        blocks = args.seeds
        rows.writerow(["dataset", "seed", "epochs", "threads", "method", "layout_s",
                       "peak_rss_mib", "recall5", "recall15", "label_agreement15",
                       "embedding_md5", "reseed_s"] + metadata_columns)
    for i, block in enumerate(blocks):
        shift = i % len(variants)
        order = variants[shift:] + variants[:shift]
        if args.accumulation and ((args.dataset == "fashion") != (args.threads == 4)):
            order.reverse()
        if args.stacked:
            # Balance position and immediate predecessors over the four settings.
            offset = i + 2 * (args.dataset == "fashion") + (args.threads == 4)
            order = [variants[(offset + j) % 4] for j in (0, 1, 3, 2)]
        if args.graph == "fused":
            order = graph_orders[i]
        if four_way:
            # Vary the relative order of the two lookups within each graph.
            order = [order[j] for j in (0, 1, 3, 2)]
            if args.dataset == "fashion":
                order.reverse()
        for method in order:
            if args.graph:
                (total, union, digest), peak, _ = measure(command + ["graph"] + inputs + [method, args.graph])
                row = [args.dataset, block, method, total, union, peak, digest]
            elif args.stacked:
                loop, coeff = method
                row = fit(loop, block, coeff) + [coeff] + start_metadata
            else:
                row = fit(method, block) + start_metadata
            rows.writerow(row)
            output.flush()
            print(*row, flush=True)
            if args.graph == "fused":
                if reference_digest is None:
                    reference_digest = digest
                elif digest != reference_digest:
                    raise ValueError(f"{args.dataset} graph differs for {method} in block {block}")
        if args.accumulation or args.stacked:
            for coeff in (("exact", "lookup_both") if args.stacked else (None,)):
                if not cmp(accumulation_file("generic", block, coeff),
                           accumulation_file(local_method, block, coeff), shallow=False):
                    raise ValueError(f"{args.dataset}, seed {block}, {args.threads} threads, {coeff}: embeddings differ")

if args.graph == "fused":
    reference = args.work / f"{args.dataset}-union-current.rds"
    for method in ["cached", "fused"]:
        candidate = args.work / f"{args.dataset}-union-{method}.rds"
        if not cmp(reference, candidate, shallow=False):
            raise ValueError(f"{method} graph differs from current")
