"""Optionally rebuild the large raw-checkpoint cache with separate R processes.

Example: python rebuild_parallel.py --rscript /path/to/Rscript --workers 8
Uses only Python's standard library. The usual R entry point can rebuild serially.
All batches/logs are retained in a new ignored tmp directory; nothing is deleted.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
import json
import os
from pathlib import Path
import subprocess
import uuid


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if not 1 <= args.workers <= 32:
        parser.error("workers must be between 1 and 32")
    root = Path(__file__).resolve().parents[2]
    files = sorted((root / "simulation_results").glob("*.RData"))
    if not files:
        parser.error("simulation_results contains no raw .RData checkpoints")
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:8]
    run = root / "tmp" / ("publication_parallel_" + stamp)
    run.mkdir(parents=True)
    r_quote = lambda path: json.dumps(str(path).replace("\\", "/"))
    builder = root / "script/simulatio_script_plot/rebuild_publication_summaries.R"
    # Contiguous batches keep file ordering deterministic within this run.
    size = (len(files) + args.workers - 1) // args.workers
    batches = [files[i:i + size] for i in range(0, len(files), size)]
    jobs = []
    parts = []
    for i, batch in enumerate(batches, 1):
        part = run / f"batch_{i:02d}"
        part.mkdir()
        selection = part / "files.txt"
        selection.write_text("\n".join(p.name for p in batch) + "\n", encoding="utf-8")
        script = part / "run.R"
        script.write_text(
            f"source({r_quote(builder)})\n"
            f"rebuild_publication_summaries({r_quote(root)}, "
            f"{r_quote(root / 'simulation_results')}, {r_quote(part)}, "
            f"checkpoint_files=readLines({r_quote(selection)}), counts_only=TRUE)\n",
            encoding="utf-8",
        )
        jobs.append((script, part / "run.log"))
        parts.append(part / "checkpoint_counts.rds")

    def run_r(job):
        script, log = job
        with log.open("w", encoding="utf-8") as stream:
            result = subprocess.run(
                [args.rscript, "--vanilla", str(script)], cwd=root,
                stdout=stream, stderr=subprocess.STDOUT,
                creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0,
            )
        if result.returncode:
            raise RuntimeError(f"R failed ({result.returncode}); see {log}")
        return script.parent.name

    print(f"Aggregating {len(files)} checkpoints in {len(jobs)} batches.", flush=True)
    print(f"Logs and intermediate counts: {run}", flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        for completed in as_completed([executor.submit(run_r, job) for job in jobs]):
            print(f"Completed {completed.result()}", flush=True)
    combine = run / "combine.R"
    prepare = root / "script/simulatio_script_plot/prepare_publication_summaries.R"
    combine.write_text(
        f"source({r_quote(prepare)})\n"
        f"prepare_publication_summaries({r_quote(root)}, "
        f"{r_quote(root / 'simulation_results')}, "
        f"{r_quote(root / 'plot/sim_plot/summary_cache')}, rebuild=TRUE, "
        f"checkpoint_parts=c({', '.join(r_quote(p) for p in parts)}))\n",
        encoding="utf-8",
    )
    print("Combining disjoint checkpoint counts...", flush=True)
    run_r((combine, run / "combine.log"))
    print("Summary cache complete: plot/sim_plot/summary_cache", flush=True)
    print("Run generate_publication_plots.R to draw the publication figures.", flush=True)


if __name__ == "__main__":
    main()
