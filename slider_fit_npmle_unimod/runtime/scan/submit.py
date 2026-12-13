"""The single public launcher routes consolidation and routine scan control."""
import argparse
import json
from pathlib import Path
import sqlite3

from recovery import Recovery, TARGET, JOURNAL
import scheduler


def ready(project):
    output = Path(project) / TARGET
    database = output / 'scheduler/state.sqlite'
    if not (output / 'MIGRATION_COMPLETE.rds').is_file() or not database.is_file():
        return False
    connection = sqlite3.connect(database.resolve().as_uri() + '?mode=ro', uri=True)
    try:
        row = connection.execute("SELECT value FROM meta WHERE name='migration_reconciled'").fetchone()
        return bool(row and json.loads(row[0]) is True)
    finally:
        connection.close()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('start', 'status', 'resume', 'pause', 'analysis'), nargs='?', default='start')
    parser.add_argument('--project', required=True)
    args = parser.parse_args(argv)
    project = Path(args.project).resolve()
    pause = project / JOURNAL / 'PAUSE'
    if args.action in ('start', 'resume') and pause.exists():
        pause.unlink()
    if ready(project):
        action = 'resume' if args.action == 'start' else args.action
        return scheduler.main([action, '--project', str(project)]) or 0
    recovery = Recovery(project)
    if args.action == 'status':
        recovery.status()
    elif args.action in ('start', 'resume'):
        recovery.start()
    elif args.action == 'pause':
        pause.parent.mkdir(parents=True, exist_ok=True)
        pause.write_text('Pause requested; finish safe consolidation before stopping dispatch.\n')
        print('Pause saved. Any active consolidation finishes safely, then the controller stops dispatching jobs.')
    else:
        raise RuntimeError('Consolidation is not complete. Run bash slider_fit_npmle_unimod/run.sh start first.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
