import sys
from pathlib import Path
import support as s
import pause


def main():
    s.verify_self()
    branch = Path(sys.argv[1]).resolve()
    mb = s.load_runtime(branch)
    s.adapt(mb, s.HERE)
    try:
        if mb.os.environ.get('SLURM_JOB_ACCOUNT') != s.ACCOUNT:
            raise RuntimeError('Unexpected controller account; no jobs submitted')
        pause.bounded_control(mb, branch)
    except Exception as exc:
        if not (branch / 'ERROR.json').exists():
            mb.atomic(branch / 'ERROR.json', dict(error=str(exc), time=mb.time.time(), job=mb.os.environ.get('SLURM_JOB_ID')))
        raise


if __name__ == '__main__':
    main()
