"""Local integration test with fake Slurm, modules and R. Run from project root."""
import hashlib
from pathlib import Path
import subprocess
import tempfile
import zipfile


KEY = "0123456789abcdef0123456789abcdef"


def main():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        parent = root / "enrichment/comparison/mix18_segdup"
        run = parent / KEY
        follow = root / "enrichment/comparison/mix18_followup" / KEY

        def put(path, body):
            dest = root / path
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(body.replace("\r\n", "\n").encode())
            dest.chmod(0o755)

        put("mix18_recover/run.sh", Path(__file__).with_name("mix18_recover.sh").read_text())
        with zipfile.ZipFile("mix18_followup.zip") as z:
            put("mix18_followup/run.sh", z.read("mix18_followup/run.sh").decode())
            put("mix18_followup/README.md", z.read("mix18_followup/README.md").decode())
        put("enrich_segdup/test", "immutable")
        for folder, file in [("mix18_recover", "run.sh"), ("mix18_followup", "run.sh"),
                             ("enrich_segdup", "test")]:
            rel = folder + "/" + file
            digest = hashlib.sha256((root / rel).read_bytes()).hexdigest()
            put(folder + "/SHA256SUMS", digest + "  " + rel + "\n")
        for tool, content in {
            "module": "true",
            "Rscript": """
echo "$* ${MIX18_KEY:-empty}" >> r.log
if [[ $2 == mix18_recover/run.R && $3 == preflight ]]; then
   echo 'Verified inputs'
   echo MIX18_KEY=${STUB_KEY:-0123456789abcdef0123456789abcdef}
fi""",
            "squeue": """
if [[ $* == *-j* ]]; then echo mx18report
elif [[ -e busy ]]; then echo "999|mf_pack|$(pwd -P)"
fi""",
            "sacct": "echo COMPLETED",
            "sbatch": """
[[ $MIX18_KEY == 0123456789abcdef0123456789abcdef ]] || exit 5
echo "$*" >> submitted
echo "$((1000 + $(wc -l < submitted)));cluster" """,
            "python3": 'echo "$*" > progress',
        }.items():
            put("bin/" + tool, "#!/usr/bin/env bash\n" + content + "\n")

        def launch(args, fail=False, env=""):
            cmd = ('export PATH="$PWD/bin:$PATH" USER=test SLURM_ARRAY_TASK_ID=12; '
                   'export MIX18_KEY=stale; ' + env + ' bash mix18_recover/run.sh ' + args)
            run = subprocess.run(["bash", "-c", cmd], cwd=str(root), stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, universal_newlines=True)
            assert bool(run.returncode) == fail, (args, run.stdout)

        launch("preflight")
        launch("start", fail=True, env="STUB_KEY=bad")
        assert not (root / "submitted").exists()
        launch("start")
        assert (run / "recovery_jobs.tsv").read_text() == "audit\t1001\nworker\t1002\nreport\t1003\n"
        assert (parent / "recovery_key.txt").read_text().strip() == KEY
        calls = (root / "submitted").read_text().splitlines()
        assert len(calls) == 10
        assert "--job-name=mx18audit" in calls[0]
        assert "--array=1-64%4" in calls[1] and "--dependency=afterok:1001" in calls[1]
        assert "--job-name=mx18report" in calls[2] and "--dependency=afterok:1002" in calls[2]
        assert "--job-name=mf_prepare" in calls[3] and "--dependency=afterok:1003" in calls[3]
        launch("status")
        assert (root / "progress").read_text().strip().endswith("--key " + KEY + " --logs")
        for step in ("audit", "worker", "report"):
            launch("_task " + KEY + " " + step)
        for subcommand in ("audit", "run 12 64", "combine"):
            assert "run.R " + subcommand + " " + KEY in (root / "r.log").read_text()
        launch("start", fail=True)
        put("busy", "active")
        launch("retry", fail=True)
        (root / "busy").unlink()
        assert len((root / "submitted").read_text().splitlines()) == 10
        launch("retry")
        assert len((root / "submitted").read_text().splitlines()) == 20
        put(run / "review.zip", "complete")
        put(follow / (follow / "latest.txt").read_text().strip() / "cache/plan.rds", "ready")
        launch("retry")
        assert len((root / "submitted").read_text().splitlines()) == 26
        put("enrich_segdup/test", "changed")
        launch("preflight", fail=True)
        print("Recovery launcher tests passed. No live Slurm calls.")


if __name__ == "__main__":
    main()
